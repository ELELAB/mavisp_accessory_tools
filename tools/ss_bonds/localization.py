#!/usr/bin/env python3
import argparse, csv, os, re, shlex, subprocess, sys, tempfile, time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests

UNI_BASE = "https://rest.uniprot.org/uniprotkb/"

# Compartments that permit stable disulfide formation
DISULFIDE_POSITIVE = {
    "endoplasmic reticulum", "er", "er lumen",
    "golgi", "golgi apparatus", "golgi lumen",
    "secreted", "extracellular", "extracellular region",
    "cell membrane (extracellular domain)", 
    "mitochondrial intermembrane space", "ims",
}

# Strongly reducing compartments (disulfides not applicable)
DISULFIDE_NEGATIVE = {
    "cytosol", "cytoplasm", "cytoplasmic", "nucleus", "nuclear", "lysosome", "vacuole",
    "mitochondrial matrix", "peroxisome", "mitochondrion matrix", "chloroplast stroma", "plastid stroma",
}

# Manual assertion evidence accepted for extracellular topological domains.
TOPOLOGY_MANUAL_EVIDENCE = {
    "ECO:0000269": "Experimental",
    "ECO:0000303": "Non-traceable author statement",
    "ECO:0000305": "Curator inference",
    "ECO:0000250": "Sequence similarity",
    "ECO:0000255": "Sequence model / sequence analysis",
    "ECO:0000312": "Imported information",
    "ECO:0007744": "Combined experimental and computational evidence",
}

_norm_re = re.compile(r"[^a-z0-9 ]+")

def norm_loc(s: str) -> str:
    s = s.strip().lower()
    s = s.replace("membrane", " membrane")
    s = _norm_re.sub("", s)
    s = re.sub(r"\s+", " ", s)
    return s

def decide_disulfide_capability(locs, extracellular_evidence):
    if not locs:
        return False, "no localization available"
    if extracellular_evidence:
        return True, "extracellular topological domain supported by accepted manual evidence"
    pos = {l for l in locs if any(
        re.search(r"\ber\b", l) if p == "er" else p in l
        for p in DISULFIDE_POSITIVE
    )}
    neg = {l for l in locs if any(n in l for n in DISULFIDE_NEGATIVE)}
    if pos:
        return True, f"allows disulfides (evidence: {sorted(list(pos))[:3]})"
    if neg and not pos:
        return False, f"reducing compartments (evidence: {sorted(list(neg))[:3]})"
    return False, "ambiguous/unsupported compartments"

def fetch_uniprot_record(acc: str, timeout: int = 25) -> Optional[Dict]:
    r = requests.get(f"{UNI_BASE}{acc}.json", timeout=timeout)
    return r.json() if r.status_code == 200 else None

def parse_uniprot_localizations(rec: Dict) -> Tuple[List[str], Optional[bool]]:
    locs: List[str] = []
    reviewed = None
    try:
        reviewed = rec.get("entryType", "") == "UniProtKB reviewed (Swiss-Prot)"
    except Exception:
        reviewed = None

    for c in rec.get("comments", []):
        if c.get("commentType") == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                for f in (sl.get("location"), sl.get("topology"), sl.get("orientation")):
                    if f and isinstance(f, dict):
                        v = f.get("value")
                        if v:
                            locs.append(norm_loc(v))

    for kw in rec.get("keywords", []):
        v = kw.get("value")
        if v:
            vv = norm_loc(v)
            if vv in {"secreted", "extracellular region"}:
                locs.append(vv)

    for xref in rec.get("uniProtKBCrossReferences", []):
        if xref.get("database") == "GO":
            props = {p["key"]: p.get("value", "") for p in xref.get("properties", []) if isinstance(p, dict) and "key" in p}
            if props.get("GoTerm") == "C":
                desc = props.get("GoTermName") or props.get("Term", "")
                if desc:
                    locs.append(norm_loc(desc))

    seen, uniq = set(), []
    for l in locs:
        if l not in seen:
            uniq.append(l); seen.add(l)
    return uniq, reviewed

def parse_uniprot_topological_domains(rec, locs):
    evidence_codes = []
    if not any("membrane" in loc for loc in locs):
        return evidence_codes
    for feature in rec.get("features", []):
        if feature.get("type") != "Topological domain":
            continue
        description = norm_loc(feature.get("description", ""))
        if description != "extracellular":
            continue

        for evidence in feature.get("evidences", []):
            code = evidence.get("evidenceCode")
            if code in TOPOLOGY_MANUAL_EVIDENCE:
                evidence_codes.append(code)
    return sorted(set(evidence_codes))

def get_uniprot_sequence(rec: Dict) -> Optional[str]:
    seq = rec.get("sequence", {}).get("value")
    return seq if isinstance(seq, str) and seq else None

def run_deeploc2_server(fasta: Path, module_load: str, workdir: Path) -> Tuple[Optional[str], Optional[str]]:
    """
    Runs:
      module load <module_load>
      mkdir -p tmp/model tmp/transformer out/
      export TORCH_HOME=tmp/model ; export TRANSFORMERS_CACHE=tmp/transformer
      deeploc2 -f <fasta> -o out/ -m Accurate -p
      rm -rf tmp
    Returns (top_label, raw_summary)
    """
    bash_script = f"""
set -euo pipefail
module load {module_load}
mkdir -p tmp/model tmp/transformer
mkdir -p out
export TORCH_HOME=$(realpath tmp/model)
export TRANSFORMERS_CACHE=$(realpath tmp/transformer)
deeploc2 -f {shlex.quote(str(fasta))} -o out/ -m Accurate -p
rm -rf tmp
"""
    try:
        proc = subprocess.run(["bash", "-lc", bash_script], cwd=str(workdir),
                              capture_output=True, text=True, timeout=7200)
    except Exception as e:
        return None, f"deeploc2 server run failed: {e}"
    if proc.returncode != 0:
        raise RuntimeError(f"DeepLoc exited {proc.returncode}: {proc.stderr[-2000:]} {proc.stdout[-1000:]}")
    out_dir = workdir / "out"
    return parse_deeploc_outputs(out_dir, "")

def parse_deeploc_outputs(out_location: Path, stdout_fallback: str) -> Tuple[Optional[str], Optional[str]]:
    files = []
    if out_location.is_file():
        files = [out_location]
    elif out_location.is_dir():
        files = sorted([p for p in out_location.iterdir() if p.suffix.lower() in {".tsv", ".csv"}],
                       key=lambda p: p.stat().st_mtime, reverse=True)
    for path in files:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
            headers = reader.fieldnames or []
            loc_column = next((h for h in headers if "loc" in h.lower()), None)
            score_column = next((h for h in headers if any(word in h.lower() for word in ("prob", "score"))), None)
            row = next(reader, None)
        if loc_column and row and row.get(loc_column, "").strip():
            location = row[loc_column].strip()
            score = row.get(score_column, "") if score_column else ""
            return location, f"{location}:{score}"
    # Never interpret process logs as localization evidence.
    return None, "No readable DeepLoc localization table."

def main():
    ap = argparse.ArgumentParser(
        description="Single-protein localization: UniProt + DeepLoc2 (server flow) -> disulfide plausibility.")
    ap.add_argument("--id", required=True, help="UniProt accession (e.g., Q9UHQ9)")
    ap.add_argument("--fasta", default=None, help="Path to FASTA; if omitted, tries <ID>.fasta or <ID>.fa in CWD; otherwise fetches sequence from UniProt.")
    ap.add_argument("--deeploc", choices=["never", "auto", "always"], default="auto",
                    help="Run DeepLoc2: never, only if UniProt lacks localization (auto), or always.")
    ap.add_argument("--module-load", default="python/3.10/modulefile",
                    help="Module passed to 'module load' for DeepLoc2 server run (default: python/3.10/modulefile)")
    ap.add_argument("-o", "--out", default="localization_summary.csv", help="Output CSV path")
    ap.add_argument("--timeout", type=int, default=25, help="Timeout for UniProt requests (seconds)")
    args = ap.parse_args()

    uid = args.id.strip()
    rec = fetch_uniprot_record(uid, timeout=args.timeout)
    if not rec:
        print(f"[WARN] UniProt fetch failed for {uid}", file=sys.stderr)
    uni_locs, reviewed = (parse_uniprot_localizations(rec) if rec else ([], None))
    extracellular_evidence = []
    if rec:
        extracellular_evidence = parse_uniprot_topological_domains(rec, uni_locs)
    seq = get_uniprot_sequence(rec) if rec else None

    basis = "none"
    locs_for_decision: List[str] = []
    deeploc_top: Optional[str] = None
    deeploc_raw: Optional[str] = None

    if uni_locs:
        basis = "uniprot"
        locs_for_decision.extend(uni_locs)

    # Should we run DeepLoc2?
    need_deeploc = (args.deeploc != "never") and (args.deeploc == "always" or not uni_locs)
    fasta_path: Optional[Path] = None

    if need_deeploc:
        if args.fasta:
            fasta_path = Path(args.fasta)
        else:
            for cand in [Path(f"{uid}.fasta"), Path(f"{uid}.fa")]:
                if cand.exists():
                    fasta_path = cand; break
        if fasta_path is None:
            # write temp FASTA if we have the UniProt sequence
            if not seq:
                print(f"[WARN] No sequence available for {uid}; skipping DeepLoc2", file=sys.stderr)
            else:
                tmpdir = Path(tempfile.mkdtemp(prefix=f"deeploc_{uid}_"))
                fasta_path = tmpdir / f"{uid}.fasta"
                with open(fasta_path, "w") as fh:
                    fh.write(f">{uid}\n")
                    for i in range(0, len(seq), 60):
                        fh.write(seq[i:i+60] + "\n")

        if fasta_path and fasta_path.exists():
            dl_top, dl_raw = run_deeploc2_server(fasta_path, args.module_load, Path.cwd())
            deeploc_top, deeploc_raw = dl_top, dl_raw
            if dl_top:
                basis = "both" if basis == "uniprot" else "deeploc"
                locs_for_decision.append(norm_loc(dl_top))

    capable, reason = decide_disulfide_capability(locs_for_decision, extracellular_evidence)

    # Write one-row CSV
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "uniprot_id", "uniprot_localizations", "uniprot_extracellular_domain_evidence",
         "uniprot_reviewed", "deeploc_top_location", "deeploc_all", "disulfide_capable", 
         "basis", "reason"]

    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerow({
            "uniprot_id": uid,
            "uniprot_localizations": "; ".join(uni_locs) if uni_locs else "",
            "uniprot_extracellular_domain_evidence": "; ".join(f"{code} ({TOPOLOGY_MANUAL_EVIDENCE[code]})"
                                                               for code in extracellular_evidence),
            "uniprot_reviewed": "" if reviewed is None else str(bool(reviewed)),
            "deeploc_top_location": deeploc_top or "",
            "deeploc_all": deeploc_raw or "",
            "disulfide_capable": str(bool(capable)),
            "basis": basis,
            "reason": reason,
        })
    print(f"Done. Wrote {out_path}")

if __name__ == "__main__":
    main()

