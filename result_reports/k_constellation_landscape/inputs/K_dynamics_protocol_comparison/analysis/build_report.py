"""Compile the standalone report. Does not run simulations or regenerate figures."""
from pathlib import Path
import subprocess,shutil
R=Path(__file__).resolve().parents[1]
cmd=['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=K_Dynamics_Timing_Input_Report','Report.tex']
for i in range(3):
 p=subprocess.run(cmd,cwd=R,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 (R/'outputs/latex_build.log').write_text(p.stdout)
 if p.returncode:raise RuntimeError(p.stdout[-5000:])
print('Built K_Dynamics_Timing_Input_Report.pdf')
