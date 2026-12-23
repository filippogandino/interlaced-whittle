from pathlib import Path
import zipfile
r=Path(__file__).resolve().parent
out=r/'legacy_zips'; out.mkdir(exist_ok=True)
for group in ('archives','market_code'):
    for folder in (r/group).iterdir():
        if folder.is_dir():
            with zipfile.ZipFile(out/(folder.name+'.zip'),'w',zipfile.ZIP_DEFLATED) as z:
                for p in sorted(folder.rglob('*')):
                    if p.is_file(): z.write(p,p.relative_to(folder))
print(out)
