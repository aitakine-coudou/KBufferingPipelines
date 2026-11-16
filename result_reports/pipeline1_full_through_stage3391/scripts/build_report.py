#!/usr/bin/env python3
"""Rebuild the already-authored archived Results/Methods and figure supplement.
Does not alter source data, run the pipeline, or automatically rewrite conclusions."""
from pathlib import Path
import argparse,hashlib,shutil,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser();p.add_argument("--skip-figures",action="store_true");a=p.parse_args()
    if not a.skip_figures:
        subprocess.run([sys.executable,str(ROOT/"scripts/plot_archived_completion.py")],check=True)
    if not shutil.which("xelatex"):raise SystemExit("XeLaTeX is required. Install a TeX distribution; compiled PDFs are supplied.")
    jobs={"main":"Full_Pipeline_Results_Methods_Archived_Draft.pdf",
          "figure_supplement":"Completion_Figure_Supplement.pdf"}
    for name,output in jobs.items():
        for iteration in range(3):
            log=ROOT/"report"/f"{name}_build_{iteration+1}.txt"
            with log.open("w") as handle:
                subprocess.run(["xelatex","-interaction=nonstopmode","-halt-on-error",name+".tex"],
                               cwd=ROOT/"report",stdout=handle,stderr=subprocess.STDOUT,check=True)
        shutil.copy2(ROOT/"report"/(name+".pdf"),ROOT/output)
        print(output,hashlib.sha256((ROOT/output).read_bytes()).hexdigest())
    print("Reporting build completed. No model simulations or numerical revalidation performed.")
if __name__=="__main__":main()
