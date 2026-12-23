# EXP-095 · Riproduzione

Da Linux con Python 3.12, NumPy, pandas e SciPy, nella cartella estratta.

    python3 controllo_segnali.py
    python3 verifica.py
    python3 avvia.py --workers 6
    python3 verifica.py

I primi due comandi verificano rispettivamente il generatore su una replica e i risultati consegnati. Il terzo rigenera tutti i dati e riscrive risultati e archivio locale. Per una prova breve usare python3 avvia.py --workers 2 --n 2 --rho 0.99 --scenario vol. Con meno di 199 repliche si generano soltanto checkpoint. Per riprendere eseguire il comando completo. Non riusare i checkpoint dopo modifiche al modello. Il programma scrive in modo atomico per replica, scenario e correlazione. I checkpoint e le serie grezze sono esclusi dall’archivio. I punteggi per pannello sono in risultati/repliche.csv.

Il nucleo Whittle in base.py deriva da EXP-091. modello.py genera i segnali e calcola entrambi gli stimatori con lo stesso periodogramma. avvia.py gestisce esecuzione e ripresa. analisi.py ricostruisce le tabelle dai checkpoint. riferimento.csv contiene le righe EWMA di EXP-091 e riferimento93.csv le potenze di EXP-093. La prima cella ρ=0,99 con volatilità è stata eseguita separatamente e poi riusata. Il disegno resta identico.

## Colonne

- r_C è la media delle correlazioni con segno a H costante, abs_C e abs_B le medie dei moduli con H costante o etichette bilanciate.
- P_pos e P_neg indicano le potenze con calibrazione sullo stesso caso. FP0_pos e FP0_neg misurano i falsi positivi con soglia del caso senza ritardo. P0_pos e P0_neg misurano le corrispondenti potenze. Tutti i tassi sono proporzioni per singola coda.
- In differenze.csv vs_zero sottrae il caso senza ritardo dello stesso metodo, vs_full sottrae la griglia completa nello stesso caso. Gli intervalli puntuali sono calcolati prima dell’arrotondamento.
- Whittle_EWMA indica la griglia completa, split_EWMA quella alternata. La voce media assegna peso uguale alle celle. vol include volatilità comune, salti include anche salti comuni. Il campo indipendente nel file delle repliche corrisponde al nullo B con etichette esattamente bilanciate.
