# Revisione teorica 2

Leggere Verifica_TSP_v2.md. Per compilare il testo usare due volte pdflatex TSP_Theory_v2.tex nella directory delle figure. Eseguire python3 audit.py per i nuovi controlli. La cartella simulations conserva codice e risultati della prima versione. Per riprodurre le simulazioni entrare in simulations e seguire le istruzioni sotto fino alla generazione delle figure. I due PDF delle figure sono già presenti nella directory superiore.



Nessun dato di mercato richiesto. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. Semi inclusi negli script. Eseguire in una nuova cartella estratta. Gli script riscrivono i CSV. I risultati originali sono già inclusi nell'archivio.

```bash
python3 check.py > checks.txt
python3 precision.py > precision.txt
python3 finite_fraction.py > finite_fraction.txt
python3 fractional.py > fractional.txt
python3 fractional_precision.py > fractional_precision.txt
python3 fixed.py > fixed.txt
python3 rolling.py > rolling.txt
python3 makefig.py
```
