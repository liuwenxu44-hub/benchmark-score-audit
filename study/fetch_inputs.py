"""Retrieve the fixed aggregate files, or verify local copies. Never replace inputs."""
import argparse, hashlib, json, tempfile, urllib.request, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLAY = ROOT / '03_Replay/input'
ARCHIVE = ROOT / '02_Original_sources/Public_Aggregate_Replay.zip'
DEFAULT = REPLAY / 'op'

def records(full=False):
    items=json.loads((REPLAY/'freeze/input_identity.json').read_text())['numeric_inputs']
    assert len(items)==6 and sum(x['filename'].endswith('.json') for x in items)==5
    if not full:
        return [i for i in items if i['filename'].endswith('.json')]
    with zipfile.ZipFile(ARCHIVE) as z:
        h=json.loads(z.read('hic/freeze/public_source.json'))
    return items+[dict(filename='supplementary_material_bbag667.zip',url=h['official_supplement_used'],
                       bytes=h['archive_bytes'],sha256=h['archive_sha256'])]

def validate(r, data):
    if len(data)!=r['bytes'] or hashlib.sha256(data).hexdigest()!=r['sha256']:
        raise ValueError('Pinned size or SHA-256 mismatch: '+r['filename'])

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--all-sources',type=Path,metavar='NEW_DIR',help='Fetch all seven upstream files to a new directory instead of filling the replay folder.')
    a.add_argument('--from-dir',type=Path,help='Read files from a local directory instead of using the network.')
    opt=a.parse_args()
    dest=opt.all_sources or DEFAULT
    if dest.exists() or dest.is_symlink(): raise SystemExit('Destination exists. No changes made: '+str(dest))
    items=records(bool(opt.all_sources))
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        build=Path(temp)/'verified'
        build.mkdir()
        for r in items:
            name=r['filename']
            if Path(name).name!=name or not r['url'].startswith('https://'): raise ValueError(name)
            if opt.from_dir:
                data=(opt.from_dir/name).read_bytes()
            else:
                with urllib.request.urlopen(r['url'],timeout=50) as response:
                    data=response.read(r['bytes']+1)
            validate(r,data)
            (build/name).write_bytes(data)
            print('SHA-256 verified',name)
        if dest.exists() or dest.is_symlink(): raise FileExistsError(dest)
        build.rename(dest)
    print('Verified files:',len(items))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Use Python with assertions enabled.')
    main()
