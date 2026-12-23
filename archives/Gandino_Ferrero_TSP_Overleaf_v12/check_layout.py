"""Run from the root of the extracted project with Python 3 and pdfLaTeX plus BibTeX."""
import re
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

def check(doc):
    for phase in range(3):
        build = subprocess.run(['pdflatex', '-interaction=nonstopmode',
            '-no-shell-escape', '-halt-on-error', '-file-line-error', doc+'.tex'],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if build.returncode:
            raise RuntimeError(build.stdout.decode(errors='replace')[-1600:])
        if doc=='main' and phase==0:
            b=subprocess.run(['bibtex','main'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if b.returncode or 'Warning--' in b.stdout:
                raise RuntimeError(b.stdout)
    log = Path(doc+'.log').read_text(errors='replace')
    aux = Path(doc+'.aux').read_text(errors='replace')
    if 'Document Class: IEEEtran ' not in log or 'This is a 10 point document.' not in log:
        raise RuntimeError('Check class and size in '+doc)
    n = int(re.search(r'Output written on .*?\((\d+) pages?',log)[1])
    limit = {'main':13, 'supplement':6}[doc]
    if n > limit:
        raise RuntimeError(f'{doc} has {n} pages. Target is {limit}.')
    problems = re.findall(r'^(?:Overfull |Missing character:|! |.*(?:Warning:|Error:)).*$',log,re.M)
    problems = [line for line in problems if not line.startswith('Package epstopdf Warning: Shell escape feature is not enabled.')]
    if problems:
        raise RuntimeError('\n'.join(problems))
    labels = dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}',aux))
    expected = ({'profile':'1','fraction':'2','fixed':'3','mom':'4','fit':'1',
       'gain':'9','high':'12','fig:1':'1','fig:2':'2','tab:5':'VI','tab:rho':'IV',
         'tab:1':'I','tab:2':'II','tab:3':'III','tab:4':'V','shrinking':'1',
         'proj':'2','conditions':'3','lin':'4','kernel':'5','finite':'6',
         'overlap':'7','cent':'8','sign':'10','fixedexact':'11'}
       if doc=='main' else {'local':'5','fixedorder':'6','target':'7',
       'finite':'8','long':'9','finitejoint':'13','tilt':'14','tab:power':'VII'})
    roman='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX'.split()
    expected.update({'sec:'+k:k for k in (roman[:14] if doc=='main' else roman[14:])})
    if any(labels.get(key)!=value for key,value in expected.items()):
        raise RuntimeError(f'Check labels in {doc}.aux')
    if doc=='main':
        cites=list(dict.fromkeys(k for block in re.findall(r'\\citation\{([^}]+)\}',aux) for k in block.split(',')))
        refs=dict(re.findall(r'\\bibcite\{([^}]+)\}\{(\d+)\}',aux))
        if cites!=list(refs) or len(refs)!=23:
            raise RuntimeError('Check order or number of references.')
        common=Path('continuity.tex').read_text()
        for key in ('hosking','price'):
            marker=chr(92)+'newcommand{'+chr(92)+key.title()+'Ref}{'+refs[key]+'}'
            if marker not in common: raise RuntimeError('Check supplement citation '+key)
        if set(re.findall(r'@article\{(\w+),',Path('references.bib').read_text()))!=set(refs):
            raise RuntimeError('The BibTeX database and article citations differ.')
        for name,val in dict(section=14,equation=12,thm=4,cor=1,figure=2,table=6).items():
            for cmd in ('setcounter','checkcount'):
                if chr(92)+cmd+'{'+name+'}{'+str(val)+'}' not in common:
                    raise RuntimeError('Counter mismatch: '+name)
    # Check literal references across two independently compiled PDFs.
    paths=sorted(Path('sections').glob('*.tex'))
    source=' '.join(p.read_text() for p in paths if p.name[:2].isdigit() and (int(p.name[:2])<15)==(doc=='main'))
    needed=(['Theorems~5--7','Theorem~5','Theorems~6 and~7','Theorem~8',
             'Theorem~9','Section~XVI','Section~XVIII','Section~XIX','Table~VII','(13)']
            if doc=='main' else ['Section~II','Section~III','Section~V','Section~VII',
            'Section~VIII','Theorem~4','(9)','(1)',r'[\HoskingRef]',r'[\PriceRef]'])
    for token in needed:
        if token not in source: raise RuntimeError('Review cross-reference '+token)
    return [doc+' OK',re.search('Document Class: .*',log)[0],
        re.search('TSP layout: .*',log)[0],f'Pages {n}/{limit}, labels {len(labels)}, underfull boxes {log.count("Underfull")}']

if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=2) as pool:
        for report in pool.map(check,['main','supplement']):
            print('\n'.join(report))
