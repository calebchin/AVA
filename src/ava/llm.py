"""Async OpenAI-compatible chat completions client for local inference servers."""

from __future__ import annotations

import asyncio
import math
import random
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType, TracebackType
from typing import Any, Self

import httpx

_RETRYABLE_STATUS_CODES = frozenset({408, 429, 500, 502, 503, 504})
_RETRYABLE_TRANSPORT_ERRORS = (
    httpx.ConnectTimeout,
    httpx.WriteTimeout,
    httpx.NetworkError,
    httpx.RemoteProtocolError,
)
_ERROR_BODY_PREVIEW_CHARS = 500
_RESERVED_REQUEST_KEYS = frozenset(
    {
        "model",
        "messages",
        "temperature",
        "seed",
        "max_tokens",
        "tools",
        "tool_choice",
        "response_format",
        "stream",
    }
)


class LLMError(RuntimeError):
    """Error raised when a chat completion request fails or returns invalid data."""

    def __init__(self, message: str, *, status_code: int | None = None) -> None:
        """Initialize the error with a message and optional HTTP status code."""
        super().__init__(message)
        self.status_code = status_code


@dataclass(frozen=True, slots=True)
class LLMConfig:
    """Connection and sampling settings for an OpenAI-compatible chat endpoint."""

    base_url: str
    model: str
    api_key: str | None = field(default=None, repr=False)
    temperature: float = 0.0
    seed: int | None = None
    max_tokens: int | None = None
    connect_timeout_s: float = 10.0
    read_timeout_s: float = 300.0
    max_retries: int = 3
    retry_backoff_s: float = 1.0
    extra_body: Mapping[str, Any] | None = None

    def __post_init__(self) -> None:
        """Validate configuration bounds, endpoint URL, and reserved keys."""
        raw_url = self.base_url.strip()
        try:
            url = httpx.URL(raw_url)
        except httpx.InvalidURL as exc:
            raise ValueError(
                f"base_url must be a valid http(s) URL, got {self.base_url!r}"
            ) from exc
        if (
            url.scheme not in ("http", "https")
            or not url.host
            or url.query
            or url.fragment
            or url.userinfo
            or any(ch in raw_url for ch in ("?", "#", "@"))
        ):
            raise ValueError(
                "base_url must be a valid http(s) URL without query, fragment, "
                f"or credentials, got {self.base_url!r}"
            )
        if not self.model.strip():
            raise ValueError("model must be non-empty")
        if not math.isfinite(self.temperature) or self.temperature < 0:
            raise ValueError(
                f"temperature must be finite and >= 0, got {self.temperature}"
            )
        if self.max_tokens is not None and self.max_tokens <= 0:
            raise ValueError(f"max_tokens must be > 0, got {self.max_tokens}")
        if not math.isfinite(self.connect_timeout_s) or self.connect_timeout_s <= 0:
            raise ValueError(
                "connect_timeout_s must be finite and > 0, "
                f"got {self.connect_timeout_s}"
            )
        if not math.isfinite(self.read_timeout_s) or self.read_timeout_s <= 0:
            raise ValueError(
                f"read_timeout_s must be finite and > 0, got {self.read_timeout_s}"
            )
        if self.max_retries < 0:
            raise ValueError(f"max_retries must be >= 0, got {self.max_retries}")
        if not math.isfinite(self.retry_backoff_s) or self.retry_backoff_s < 0:
            raise ValueError(
                f"retry_backoff_s must be finite and >= 0, got {self.retry_backoff_s}"
            )
        if self.extra_body is not None:
            frozen_extra = MappingProxyType(dict(self.extra_body))
            collisions = sorted(_RESERVED_REQUEST_KEYS & frozen_extra.keys())
            if collisions:
                raise ValueError(
                    f"extra_body cannot set reserved request fields: {collisions}"
                )
            object.__setattr__(self, "extra_body", frozen_extra)


@dataclass(frozen=True, slots=True)
class ToolCall:
    """Single tool call emitted by the model in a chat completion turn."""

    id: str
    name: str
    arguments: str


@dataclass(frozen=True, slots=True)
class Usage:
    """Token and prefix-cache usage counters reported for one completion turn."""

    prompt_tokens: int | None = None
    cached_prompt_tokens: int | None = None
    completion_tokens: int | None = None
    reasoning_tokens: int | None = None
    total_tokens: int | None = None


@dataclass(frozen=True, slots=True)
class ChatResponse:
    """Parsed chat completion response with reasoning trace, tool calls, and usage."""

    content: str | None
    reasoning_content: str | None
    tool_calls: tuple[ToolCall, ...]
    finish_reason: str | None
    usage: Usage
    latency_s: float
    model: str | None
    raw: dict[str, Any]
    attempts: int = 1


def _opt_int(mapping: Mapping[str, Any], key: str) -> int | None:
    """Return an integer value for `key` in `mapping`, or `None` if absent/non-int."""
    value = mapping.get(key)
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    return None


def json_schema_response_format(
    name: str,
    schema: dict[str, Any],
    *,
    strict: bool = True,
) -> dict[str, Any]:
    """Return a `response_format` enforcing `schema` with `name` and `strict`."""
    cleaned_name = name.strip()
    if not cleaned_name:
        raise ValueError("schema name must be non-empty")
    return {
        "type": "json_schema",
        "json_schema": {
            "name": cleaned_name,
            "strict": strict,
            "schema": schema,
        },
    }


def _build_payload(
    config: LLMConfig,
    messages: Sequence[dict[str, Any]],
    *,
    tools: Sequence[dict[str, Any]] | None = None,
    tool_choice: str | dict[str, Any] | None = None,
    response_format: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Return a `/chat/completions` JSON body from `config`, `messages`, and options."""
    if not messages:
        raise ValueError("messages must be non-empty")
    if tool_choice is not None and not tools:
        raise ValueError("tool_choice requires non-empty tools")

    payload: dict[str, Any] = {
        "model": config.model.strip(),
        "messages": list(messages),
        "temperature": config.temperature,
    }
    if config.seed is not None:
        payload["seed"] = config.seed
    if config.max_tokens is not None:
        payload["max_tokens"] = config.max_tokens
    if tools:
        payload["tools"] = list(tools)
    if tool_choice is not None:
        payload["tool_choice"] = tool_choice
    if response_format is not None:
        payload["response_format"] = response_format
    if config.extra_body:
        payload.update(config.extra_body)
    return payload


def _parse_response(
    data: Any,
    latency_s: float,
    *,
    attempts: int = 1,
    status_code: int | None = None,
) -> ChatResponse:
    """Return a `ChatResponse` parsed from `data` with `latency_s` and `attempts`."""
    if not isinstance(data, dict):
        raise LLMError(
            "Chat completion payload must be a JSON object",
            status_code=status_code,
        )

    choices = data.get("choices")
    if not isinstance(choices, list) or not choices or not isinstance(choices[0], dict):
        if data.get("error") is not None:
            preview = str(data["error"])[:_ERROR_BODY_PREVIEW_CHARS]
            raise LLMError(
                f"Chat completion payload returned error: {preview}",
                status_code=status_code,
            )
        raise LLMError(
            "Chat completion payload is missing choices[0]",
            status_code=status_code,
        )
    choice = choices[0]

    message = choice.get("message")
    if not isinstance(message, dict):
        raise LLMError(
            "Chat completion choice is missing message object",
            status_code=status_code,
        )

    content = message.get("content")
    if content is not None and not isinstance(content, str):
        raise LLMError(
            "Message content must be a string or null",
            status_code=status_code,
        )

    raw_reasoning = message.get("reasoning_content")
    if raw_reasoning is not None and not isinstance(raw_reasoning, str):
        raise LLMError(
            "Reasoning content must be a string or null",
            status_code=status_code,
        )
    if raw_reasoning:
        reasoning: str | None = raw_reasoning
    else:
        alt_reasoning = message.get("reasoning")
        if alt_reasoning is not None and not isinstance(alt_reasoning, str):
            raise LLMError(
                "Reasoning content must be a string or null",
                status_code=status_code,
            )
        reasoning = alt_reasoning or None

    tool_calls: list[ToolCall] = []
    raw_tool_calls = message.get("tool_calls")
    if raw_tool_calls is not None:
        if not isinstance(raw_tool_calls, list):
            raise LLMError(
                "Message tool_calls must be a list",
                status_code=status_code,
            )
        for item in raw_tool_calls:
            if not isinstance(item, dict):
                raise LLMError(
                    "Each tool_call entry must be an object",
                    status_code=status_code,
                )
            call_id = item.get("id")
            fn = item.get("function")
            if not isinstance(call_id, str) or not call_id.strip():
                raise LLMError(
                    "Tool call is missing non-empty string id",
                    status_code=status_code,
                )
            if not isinstance(fn, dict):
                raise LLMError(
                    "Tool call is missing function object",
                    status_code=status_code,
                )
            name = fn.get("name")
            arguments = fn.get("arguments")
            if (
                not isinstance(name, str)
                or not name.strip()
                or not isinstance(arguments, str)
            ):
                raise LLMError(
                    "Tool call function must have non-empty string name and string "
                    "arguments",
                    status_code=status_code,
                )
            tool_calls.append(ToolCall(id=call_id, name=name, arguments=arguments))

    finish_reason = choice.get("finish_reason")
    if finish_reason is not None and not isinstance(finish_reason, str):
        raise LLMError(
            "finish_reason must be a string or null",
            status_code=status_code,
        )

    raw_usage = data.get("usage")
    if raw_usage is None:
        usage = Usage()
    elif isinstance(raw_usage, dict):
        prompt_details = raw_usage.get("prompt_tokens_details")
        completion_details = raw_usage.get("completion_tokens_details")
        cached = (
            _opt_int(prompt_details, "cached_tokens")
            if isinstance(prompt_details, dict)
            else None
        )
        reasoning_tokens = (
            _opt_int(completion_details, "reasoning_tokens")
            if isinstance(completion_details, dict)
            else None
        )
        usage = Usage(
            prompt_tokens=_opt_int(raw_usage, "prompt_tokens"),
            cached_prompt_tokens=cached,
            completion_tokens=_opt_int(raw_usage, "completion_tokens"),
            reasoning_tokens=reasoning_tokens,
            total_tokens=_opt_int(raw_usage, "total_tokens"),
        )
    else:
        raise LLMError(
            "usage field must be an object or null",
            status_code=status_code,
        )

    raw_model = data.get("model")
    model = raw_model if isinstance(raw_model, str) else None

    return ChatResponse(
        content=content,
        reasoning_content=reasoning,
        tool_calls=tuple(tool_calls),
        finish_reason=finish_reason,
        usage=usage,
        latency_s=latency_s,
        model=model,
        raw=data,
        attempts=attempts,
    )


class LLMClient:
    """Async OpenAI-compatible client sharing an `httpx.AsyncClient` connection pool."""

    def __init__(
        self,
        config: LLMConfig,
        client: httpx.AsyncClient | None = None,
    ) -> None:
        """Initialize the client with `config` and an optional `httpx.AsyncClient`."""
        self._config = config
        self._endpoint = f"{config.base_url.strip().rstrip('/')}/chat/completions"
        api_key = config.api_key.strip() if config.api_key is not None else ""
        self._headers: dict[str, str] = (
            {"Authorization": f"Bearer {api_key}"} if api_key else {}
        )
        self._timeout = httpx.Timeout(
            connect=config.connect_timeout_s,
            read=config.read_timeout_s,
            write=config.connect_timeout_s,
            pool=None,
        )
        self._owns_client = client is None
        self._client = (
            client if client is not None else httpx.AsyncClient(timeout=self._timeout)
        )

    async def __aenter__(self) -> Self:
        """Enter the async context and return the client."""
        return self

    async def __aexit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        """Close the managed HTTP client when exiting the async context."""
        await self.aclose()

    async def aclose(self) -> None:
        """Close the underlying HTTP client if owned by this `LLMClient`."""
        if self._owns_client:
            await self._client.aclose()

    async def chat(
        self,
        messages: Sequence[dict[str, Any]],
        *,
        tools: Sequence[dict[str, Any]] | None = None,
        tool_choice: str | dict[str, Any] | None = None,
        response_format: dict[str, Any] | None = None,
    ) -> ChatResponse:
        """Send `messages` with optional tools/schema and return a `ChatResponse`."""
        payload = _build_payload(
            self._config,
            messages,
            tools=tools,
            tool_choice=tool_choice,
            response_format=response_format,
        )

        t0 = time.monotonic()
        for attempt in range(self._config.max_retries + 1):
            try:
                response = await self._client.post(
                    self._endpoint,
                    json=payload,
                    headers=self._headers,
                    timeout=self._timeout,
                )
            except httpx.ReadTimeout as exc:
                raise LLMError(
                    f"Read timed out after {self._config.read_timeout_s}s from "
                    f"{self._endpoint}"
                ) from exc
            except _RETRYABLE_TRANSPORT_ERRORS as exc:
                if attempt < self._config.max_retries:
                    await self._sleep_backoff(attempt)
                    continue
                raise LLMError(f"Request to {self._endpoint} failed: {exc}") from exc
            except httpx.RequestError as exc:
                raise LLMError(f"Request to {self._endpoint} failed: {exc}") from exc

            status = response.status_code
            if status in _RETRYABLE_STATUS_CODES and attempt < self._config.max_retries:
                await self._sleep_backoff(attempt)
                continue
            if not 200 <= status < 300:
                preview = response.text[:_ERROR_BODY_PREVIEW_CHARS]
                raise LLMError(
                    f"HTTP {status} from {self._endpoint}: {preview}",
                    status_code=status,
                )

            try:
                data = response.json()
            except ValueError as exc:
                raise LLMError(
                    f"Invalid JSON response from {self._endpoint}",
                    status_code=status,
                ) from exc
            return _parse_response(
                data,
                time.monotonic() - t0,
                attempts=attempt + 1,
                status_code=status,
            )

        raise AssertionError("Unreachable retry loop exit")

    async def _sleep_backoff(self, attempt: int) -> None:
        """Sleep for the jittered exponential backoff duration for `attempt`."""
        delay = self._config.retry_backoff_s * (2**attempt)
        if delay > 0:
            await asyncio.sleep(delay * random.uniform(0.5, 1.0))
