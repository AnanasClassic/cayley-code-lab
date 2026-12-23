"""Timed comparison of variable split ranks under the same memory limit."""
from covergrid import setup
from pathlib import Path
import json
if __name__=='__main__':
    prev=json.loads(Path('results/projdev/plan.json').read_bytes())
    ms='pbstar uniform pathu plain pathplain path pathw all route short quick steady expanded auto combined optimal'.split()
    setup('pathdev',prev['cases'],2.,2,ms,352047691)
