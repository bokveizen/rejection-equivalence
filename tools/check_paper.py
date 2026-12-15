"""Check the saved-count reproduction after running the figures workflow."""

import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "outputs/paper"
EXPECTED = ROOT / "experiments/results/expected"
LABELS = {
    "real_additional_share": "Mean additional rejection ratio",
    "real_profile_density": "Empirical approval density",
    "real_agreement_cdfs": "Additional rejection ratio threshold",
}


def main():
    report = json.loads((OUTPUT / "reproduction-validation.json").read_bytes())
    if (report["status"] != "PASS" or report["mode"] != "saved-counts"
            or set(report["numerical_summaries_matched"]) != {
                "summary.json", "density_summary.json", "appendix_summary.json"
            }):
        raise SystemExit("Expected a successful saved-count validation")
    tables = {p.name: p.read_bytes() for p in EXPECTED.glob("*.tex")}
    actual = {p.name: p.read_bytes() for p in (OUTPUT / "empirical_data").glob("*.tex")}
    if len(tables) != 12 or tables != actual:
        changed = sorted(n for n in tables.keys() | actual.keys() if tables.get(n) != actual.get(n))
        raise SystemExit(f"Expected 12 matching tables. Differences: {changed}")
    for name, label in LABELS.items():
        pdf = OUTPUT / "figures" / f"{name}.pdf"
        text = subprocess.check_output(["pdftotext", "-layout", pdf, "-"], text=True)
        if label not in " ".join(text.split()):
            raise SystemExit(f"Missing label in {pdf.name}: {label}")
    print("PASS: 3 numerical summaries, 12 tables and 3 labeled figures")


if __name__ == "__main__":
    main()
