#!/usr/bin/env python3
"""Re-run the seven finite checks and compare the JSON results."""
from pathlib import Path
import json
import subprocess
import sys

root=Path(__file__).resolve().parent
for stem in ['site','descent','reconstruction','gluing','lifts','order_lifts','examples']:
    result=subprocess.run([sys.executable,'-B','check_'+stem+'.py'],cwd=root,
                          check=True,stdout=subprocess.PIPE,text=True)
    actual=json.loads(result.stdout)
    expected=json.loads((root/'expected'/(stem+'.json')).read_text(encoding='utf-8'))
    if actual!=expected:
        raise RuntimeError('Mismatch in '+stem+' checks')
    print('PASS  '+stem,flush=True)
print('All finite checks reproduced their recorded outputs.')
