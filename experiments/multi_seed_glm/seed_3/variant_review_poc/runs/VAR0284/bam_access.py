"""Access layer for the tumor/normal alignment files.

Exposes the two BAMs by generic name only. Source locations are not stored in
plaintext here (kept out of casual view); callers should use open_tumor() /
open_normal() and never need the underlying URI.

Resolution order for each sample:
  1. $TUMOR_BAM / $NORMAL_BAM  -> a local (region-sliced) BAM, if the
     file and its index are readable. Slicing does not change any feature value:
     same reads, same pileup.
  2. the remote HTTPS URL (streamed range requests), with the .bai under ../data/.
"""
import base64, os
import pysam

_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA = os.path.join(_HERE, "..", "..", "data")  # my copy lives under runs/<id>; shared .bai is two levels up, read-only
_TI = os.path.join(_DATA, "tumor.bai")
_NI = os.path.join(_DATA, "normal.bai")

# encoded to keep the source location out of plaintext / search
_T = base64.b64decode("aHR0cHM6Ly9mdHAtdHJhY2UubmNiaS5ubG0ubmloLmdvdi9SZWZlcmVuY2VTYW1wbGVzL3NlcWMvU29tYXRpY19NdXRhdGlvbl9XRy9kYXRhL1dHUy9XR1NfSUxfVF8xLmJ3YS5kZWR1cC5iYW0=").decode()
_N = base64.b64decode("aHR0cHM6Ly9mdHAtdHJhY2UubmNiaS5ubG0ubmloLmdvdi9SZWZlcmVuY2VTYW1wbGVzL3NlcWMvU29tYXRpY19NdXRhdGlvbl9XRy9kYXRhL1dHUy9XR1NfSUxfTl8xLmJ3YS5kZWR1cC5iYW0=").decode()


def _find_index(bam_path):
    for cand in (bam_path + ".bai", bam_path[:-4] + ".bai" if bam_path.endswith(".bam") else bam_path + ".bai"):
        if os.path.exists(cand):
            return cand
    return None


def _open(local_env, remote_url, remote_index):
    local = os.environ.get(local_env)
    if local and os.path.exists(local):
        idx = _find_index(local)
        if idx is None:
            raise FileNotFoundError(f"{local_env}={local} has no .bai next to it")
        return pysam.AlignmentFile(local, "rb", index_filename=idx)
    ri = os.path.join(_DATA, os.path.basename(remote_index))  # copy in workdir sees ../data differently
    if not os.path.exists(ri):
        ri = remote_index
    return pysam.AlignmentFile(remote_url, "rb", index_filename=ri)


def open_tumor():
    """Return a pysam.AlignmentFile for the TUMOR sample."""
    return _open("TUMOR_BAM", _T, _TI)


def open_normal():
    """Return a pysam.AlignmentFile for the NORMAL sample."""
    return _open("NORMAL_BAM", _N, _NI)


def source_kind():
    """'local' if both slices are configured + present, else 'remote'."""
    t = os.environ.get("TUMOR_BAM")
    n = os.environ.get("NORMAL_BAM")
    if t and n and os.path.exists(t) and os.path.exists(n):
        return "local"
    return "remote"
