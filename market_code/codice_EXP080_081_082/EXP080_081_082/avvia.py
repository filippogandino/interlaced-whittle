from pathlib import Path
import subprocess,sys,threading
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent
def run(name):
 with (P/(name+'.log')).open('a') as log:
  with subprocess.Popen([sys.executable,'-u',str(P/name/'run.py'),'--workers','8',*sys.argv[1:]],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True) as proc:
   for line in proc.stdout:
    print(name,line.rstrip(),flush=True)
    log.write(line);log.flush()
   return proc.wait()
if __name__=='__main__':
 with ThreadPoolExecutor(3) as pool:
  result=list(pool.map(run,['EXP080','EXP081','EXP082']))
 sys.exit(int(any(result)))
