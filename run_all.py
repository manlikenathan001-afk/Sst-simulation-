"""Run the full study: simulate both models, analyse, and draw the figures."""
import subprocess, sys
for cmd in (["sim.py", "lft"], ["sim.py", "sst"], ["analysis.py"], ["plots.py"]):
    print("Running", " ".join(cmd)); subprocess.run([sys.executable] + cmd, check=True)
print("Done. See results/results.json and the figures folder.")
