"""
Merge the vendor's own structure drawings into the catalogue.

The vendor's drawing is the primary source. It is the supplier's own statement of
which molecule they sell, so nothing else answers "which compound is this" better.
A structure we build by nitrosating the parent drug is only ever a guess at that
question, and a guess that picks the wrong nitrogen produces a confident category
for a molecule nobody sells.

Order of preference:

  1. CAS number present -> the drawing and PubChem are CROSS-CHECKED.
     They agree  -> keep the PubChem structure. Same molecule either way, but
                    PubChem is an exact record rather than an optical
                    reconstruction, so it carries no reading error.
     They differ -> take neither. Flag the row and score nothing, because one of
                    the two is wrong and only a chemist can say which.
  2. No CAS, drawing present -> use the drawing. There is nothing to check it
     against, so it is marked drawing_only and stays open to review.
  3. No drawing -> unchanged by this tool. A CAS keeps its PubChem structure; with
     neither, the row keeps the structure inferred from its parent drug.

Every row comes out carrying `structure_basis`, which says plainly where its
structure came from. That is the field to report, not `confidence`: a structure
inferred from a parent drug was labelled "medium" confidence because exactly one
nitrosation site existed, which says the guess was unambiguous, not that it was
right.

WHY THIS REPLACES THE EARLIER RULE. The previous policy kept our own structure at
medium confidence and took the picture only at low or unresolved. It rested on
adjudicating 22 rows against the workbook's category column, which at medium
confidence split 2 for the image against 4 for the inference. Independent manual
review of seven compounds by a co-author later found the inference wrong on three
of four checkable rows, and in two of those the vendor's drawing had been sitting
in the workbook unused. Six adjudications is too thin a basis to outrank the
source document.

    python tools/merge_osr.py --dry-run
    python tools/merge_osr.py

ONE NAME, SEVERAL DIFFERENT PICTURES. Records are matched to the catalogue by name,
and two workbook rows can share a name while showing different pictures ("ABCRC-1
Dinitroso Impurity" appears on two sheets, once with the dinitroso compound and once
with a reused mono-nitroso picture). Taking whichever record happens to come first
would make the result depend on sheet order. Instead: if the readings differ, keep
only those carrying the number of N-nitroso groups the NAME implies
(groups_from_name, the same rule fetch_structures.py uses); if exactly one reading
survives, use it; otherwise take no picture, keep our structure and flag the row.

RUN IT ONCE, ON THE OUTPUT OF fetch_structures.py. The tool refuses to run on data
it has already merged, so that a corrected picture can never be blocked by an
earlier reading of a wrong one.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT))

from cpca import score_smiles  # noqa: E402
from resolve import FDALimits, groups_from_name  # noqa: E402

RDLogger.DisableLog("rdApp.*")

OSR = ROOT / "data" / "osr_results.json"
RESULTS = ROOT / "data" / "resolved_structures.json"

N_NITROSO = Chem.MolFromSmarts("[#7][#7]=[O]")


def inchikey(smiles: str | None) -> str | None:
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return Chem.MolToInchiKey(mol) if mol else None


def same_structure(a: str | None, b: str | None) -> bool:
    """Same molecule? Compared on the full InChIKey, so tautomer-free and canonical."""
    ka, kb = inchikey(a), inchikey(b)
    return ka is not None and ka == kb


def nitroso_count(smiles: str) -> int | None:
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return len(mol.GetSubstructMatches(N_NITROSO)) if mol else None


def pick_reading(name: str, records: list[dict]) -> tuple[dict | None, str]:
    """The one image reading to use for this catalogue name, and how it was chosen.

    Returns (record, "only_reading" | "name_nitroso_count") or (None, "ambiguous").
    """
    distinct = {r["osr_smiles"] for r in records}
    if len(distinct) == 1:
        return records[0], "only_reading"
    want = groups_from_name(name)
    fits = [r for r in records if nitroso_count(r["osr_smiles"]) == want]
    if len({r["osr_smiles"] for r in fits}) == 1:
        return fits[0], "name_nitroso_count"
    return None, "ambiguous"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    osr_rows = json.loads(OSR.read_text(encoding="utf-8"))
    by_name: dict[str, list[dict]] = {}
    for r in osr_rows:
        if r.get("osr_smiles"):
            by_name.setdefault(r["impurity_name"].strip().lower(), []).append(r)

    rows = json.loads(RESULTS.read_text(encoding="utf-8"))
    if any(r.get("method") == "image_recognition" for r in rows):
        raise SystemExit(
            "resolved_structures.json already contains image-derived rows, so it has been "
            "merged before. Run python tools/fetch_structures.py first. "
            "Merging (or comparing) on already-merged data treats an earlier "
            "image result as our own structure and protects it - which is how a "
            "corrected picture would fail to replace a wrong one.")
    fda = FDALimits()

    stats = Counter()
    changes, flagged = [], []

    for row in rows:
        records = by_name.get(row["impurity_name"].strip().lower())
        if not records:
            continue
        stats["has an image"] += 1
        osr, how = pick_reading(row["impurity_name"], records)
        if osr is None:
            row["image_disagrees"] = (
                f"{len(records)} workbook pictures carry this name and read as different "
                "structures; none matches the number of N-nitroso groups the name implies "
                "uniquely, so no picture was used. Worth a look.")
            flagged.append(row)
            stats["several different pictures, none chosen (flagged)"] += 1
            continue
        if how == "name_nitroso_count":
            stats["several different pictures, chosen by the name's nitroso count"] += 1

        # A CAS number means we can check the drawing against an exact record.
        if row.get("confidence") == "high" and row.get("smiles"):
            if same_structure(row["smiles"], osr["osr_smiles"]):
                # Same molecule. Keep PubChem's copy: no optical reading error.
                row["structure_basis"] = "cas_verified_drawing_agrees"
                stats["CAS-verified, drawing agrees (kept PubChem)"] += 1
            else:
                # One of the two is wrong and we cannot tell which. Score neither.
                row["needs_review"] = (
                    "The vendor's drawing and the CAS lookup give different molecules. "
                    f"Optical recognition of {osr['image']} reads as "
                    f"{osr['osr_smiles']} (Category {osr.get('osr_category')}); the CAS "
                    f"resolves to {row['smiles']} (Category {row.get('category')}). "
                    "Not scored pending manual review.")
                row["structure_basis"] = "conflict_needs_review"
                row |= {"scored": False, "category": None, "ai_ng_day": None,
                        "potency_score": None, "factors": [], "triage_exit": None}
                # The governing limit goes with the score. A limit FDA publishes
                # under this name still stands; a CPCA prediction for a structure
                # we have just declined to choose does not.
                pub = fda.lookup(row["impurity_name"])
                row["final_ai_ng_day"] = pub.ai_ng_day if pub else None
                row["final_basis"] = f"fda_{pub.basis}" if pub else None
                flagged.append(row)
                stats["CAS-verified, drawing DISAGREES (flagged, unscored)"] += 1
            continue

        before_cat = row.get("category")
        result = score_smiles(osr["osr_smiles"])

        row["smiles"] = osr["osr_smiles"]
        row["method"] = "image_recognition"
        row["confidence"] = "medium"      # a read drawing, never treated as verified
        row["structure_basis"] = "drawing_only"
        row["structure_note"] = (
            f"Read from the vendor's structure drawing ({osr['image']}) by DECIMER "
            "optical recognition. No CAS number was available to cross-check it "
            "against, so this is the vendor's molecule as read, not a verified "
            "lookup. Confirm before relying on it.")
        row.pop("candidates", None)
        row.pop("n_candidates", None)
        row.pop("issue", None)

        if result.applicable:
            site = result.governing_site
            row |= {
                "scored": True,
                "category": result.category,
                "ai_ng_day": result.ai_ng_day,
                "potency_score": site.potency_score if site else None,
                "factors": [{"name": f.name, "score": f.score,
                             "reference": f.reference, "uncertain": f.uncertain}
                            for f in (site.factors if site else [])],
                "triage_exit": site.triage_exit if site else None,
                "warnings": result.warnings,
            }
            stats["took the image"] += 1
            if before_cat is None:
                stats["  ... newly scoreable" ] += 1
            elif before_cat != result.category:
                stats["  ... category changed"] += 1
                changes.append((row["impurity_name"], before_cat, result.category))
        else:
            # Clear the scoring the inferred structure left behind. Without this the
            # row keeps a category belonging to a molecule we have just replaced.
            row |= {"scored": False, "issue": result.not_applicable_reason,
                    "category": None, "ai_ng_day": None, "potency_score": None,
                    "factors": [], "triage_exit": None}
            stats["image read but CPCA does not apply"] += 1

        pub = fda.lookup(row["impurity_name"])
        row["final_ai_ng_day"] = pub.ai_ng_day if pub else row.get("ai_ng_day")
        if pub:
            row["final_basis"] = f"fda_{pub.basis}"
        else:
            # Only call it a CPCA prediction when there is a prediction. A drawing
            # that read as out of scope cleared the category just above, so labelling
            # the row "cpca_prediction" would name a basis for a limit it does not
            # have, which is what let an unscoreable row look scored before.
            row["final_basis"] = "cpca_prediction" if row.get("scored") else None

    # Every row says plainly where its structure came from.
    BASIS = {"cas_lookup": "cas_verified", "image_recognition": "drawing_only",
             "parent_nitrosation": "inferred_from_parent"}
    for row in rows:
        if row.get("structure_basis"):
            continue
        row["structure_basis"] = (BASIS.get(row.get("method"), "unresolved")
                                  if row.get("smiles") else "unresolved")
    basis = Counter(r["structure_basis"] for r in rows)

    print("=" * 72)
    print("  STRUCTURE PROVENANCE, ALL ROWS")
    print("=" * 72)
    for key, n in basis.most_common():
        print(f"    {key:<44} {n:>4}")
    print()
    print("=" * 72)
    print("  MERGE SUMMARY")
    print("=" * 72)
    for key, n in stats.most_common():
        print(f"    {key:<44} {n:>4}")
    print()

    if changes:
        print(f"  {len(changes)} potency categories changed by the image:")
        for name, before, after in changes[:20]:
            arrow = "stricter" if (after or 9) < (before or 9) else "looser"
            print(f"    {name[:48]:<48} {before} -> {after}  ({arrow})")
        print()

    if flagged:
        print(f"  {len(flagged)} rows flagged for manual review "
              f"(drawing and CAS lookup disagree, left unscored):")
        for row in flagged[:10]:
            print(f"    {row['impurity_name'][:60]}")
        print()

    if args.dry_run:
        print("  dry run, nothing written.")
    else:
        RESULTS.write_text(json.dumps(rows, indent=1), encoding="utf-8")
        print(f"  updated {RESULTS.relative_to(ROOT)}")
        print("  next: python tools/export_report.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
