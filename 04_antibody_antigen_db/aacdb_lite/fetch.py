"""Download mmCIF files from the RCSB PDB (only files.rcsb.org is needed)."""
import gzip
import time
import urllib.request
from pathlib import Path

URL = "https://files.rcsb.org/download/{pdb_id}.cif.gz"


def read_id_list(path: Path) -> list[str]:
    """One PDB ID per line; blank lines and '#' comments are ignored."""
    ids = []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            ids.append(line.upper())
    return list(dict.fromkeys(ids))  # de-duplicate, keep order


def fetch(pdb_id: str, out_dir: Path, retries: int = 3) -> Path:
    """Download one structure as <out_dir>/<ID>.cif; skip if already present."""
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"{pdb_id.upper()}.cif"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    url = URL.format(pdb_id=pdb_id.upper())
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                dest.write_bytes(gzip.decompress(resp.read()))
            return dest
        except Exception as exc:  # network hiccup: back off and retry
            if attempt == retries:
                raise RuntimeError(f"{pdb_id}: download failed ({exc})") from exc
            time.sleep(2 * attempt)
    return dest
