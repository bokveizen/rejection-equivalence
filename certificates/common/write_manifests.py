"""Explicitly rebuild inventories after reviewing a reconstructed release.
Never called by a verifier. A refreshed hash is not a proof of acceptance.
"""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from common.integrity import IDS,inventory
COMMITS={'manuscript':'6fa8dd7c4930d3b895f28dd9845a2585f7c085b5',
         'repository':'1db5d6f728a5b7bc253c6620aa8b05011f489ac0'}
def write(root,comparison):
    data={'schema':'certificate-inputs-v1','comparison':comparison or 'all',
          'certificate_ids':IDS.get(comparison,[i for v in IDS.values() for i in v]),
          'source_commits':COMMITS,'files':inventory(root)}
    (root/'MANIFEST.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(comparison or 'all',len(data['files']),'files')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reviewed',action='store_true',required=True,
                   help='Confirm that path/data/code changes were reviewed; does not bypass replay')
    p.parse_args()
    for family in IDS:write(ROOT/family,family)
    write(ROOT,None)
if __name__=='__main__':main()
