# Error Covariance of Interlaced Whittle Estimates in Overlapping Windows

Filippo Gandino e Renato Ferrero · IEEE Transactions on Signal Processing · v12 · 23 dicembre 2026

## Overleaf

Caricare lo ZIP come progetto. Con pdfLaTeX compilare main.tex e poi selezionare supplement.tex come documento principale per ottenere il supplemento. Overleaf gestisce BibTeX. Su una distribuzione TeX Live con IEEEtran, la procedura manuale è pdfLaTeX, BibTeX su main, altre due passate pdfLaTeX. Il supplemento si compila da solo con pdfLaTeX.

references.bib è l'unica bibliografia. Lo stile numerico ieeetr stampa i DOI tramite il campo note e la macro doi di macros.tex. Aggiornare insieme i campi doi e note. Il supplemento rinvia all'elenco principale. Se varia l'ordine aggiornare HoskingRef e PriceRef in continuity.tex, ora 21 e 22. Lo stesso file controlla i contatori tra i documenti.

## Riproduzione

Dalla radice del progetto con Python 3, NumPy, SciPy e Matplotlib. Per i risultati sperimentali serve anche pandas.

- python3 check_layout.py compila con BibTeX e tre passate di pdfLaTeX. Verifica gli avvisi, le etichette, i principali rinvii tra i due PDF, l'ordine delle 23 voci e i limiti di 13 e 6 pagine. La segnalazione epstopdf con shell escape disattivata è prevista.
- python3 figures/overlap.py ricrea figures/overlap.csv mediante contrazioni finite. python3 figures/plot.py rigenera profiles.pdf e overlap.pdf. Entrambe le figure sono già incluse.
- python3 audit.py controlla contrazioni, segni, quadratura, cancellazione del primo ritardo, somma parziale, risposta lineare finita e fattori di sovrapposizione. La banda 0,43 consente due griglie sufficientemente grandi nei test piccoli. Le verifiche numeriche di interesse applicativo usano 0,2.
- python3 coefficients.py ricalcola i coefficienti per correlazione 0,9 con seme 4135 e quadratura corretta. response.py contiene le funzioni di integrazione. L'esecuzione diretta di response.py genera coefficients.csv.
- python3 check_experiments.py DIRECTORY [ARCHIVIO_NULLI] ricalcola i riepiloghi dalle repliche salvate. DIRECTORY deve contenere risultati_EXP080.zip e risultati_EXP084.zip fino a risultati_EXP087.zip. I primi due sono anche in Verifica_EXP084.zip. Il secondo argomento facoltativo è Controllo_nulli_indipendenti_v2.zip.

## Ambito della verifica

Il progetto è compilabile senza dati o codice esterno agli usuali pacchetti TeX. Non contiene prezzi, rendimenti, repliche di mercato, archivi Monte Carlo completi o dati riservati. Gli archivi di ricerca restano separati. Per i controlli storici consultare TSP_Theory.zip, Fractional_EWMA_checks.zip, Rolling_Power_checks_v2.zip e gli archivi indicati sopra. Il controllo sulle repliche non ripete la generazione delle serie.

Il supplemento contiene i Teoremi 5–9 e la Tabella VII. Per le ipotesi e le dimostrazioni si vedano le sezioni XV–XIX. L'articolo contiene le sezioni I–XIV, le Tabelle I–VI e una dichiarazione sulla disponibilità dei dati e del codice.

## Verifica delle scale finite del Teorema 6

Eseguire python3 scaling_check.py con NumPy e SciPy per replicare il controllo della sezione VIII. Il seme è 20261223. Il programma genera 256 lotti di 128 traiettorie ARFIMA gaussiane indipendenti, con d = −0,3 e guadagno 0,1. La normalizzazione causale usa i soli campioni precedenti. Si scartano 512 campioni e si prendono somme parziali sugli stessi percorsi a cinque scale da 256 a 4096. Il file scaling_check.txt conserva l'output. L'errore standard delta tiene conto dell'appaiamento delle somme. Misura l'incertezza Monte Carlo, non la distanza dall'esponente asintotico. La sezione XVI esplicita la correzione di ordine sublineare e la dipendenza dall'ordine dei limiti.

## V12 · Sezione XI

La Tabella III presenta il confronto appaiato di EXP-092 e la IV la griglia di EXP-091. Le ultime due righe della IV usano gli stessi pannelli della III. Le Tabelle V e VI sono le precedenti IV e V. La VII nel supplemento riguarda il disegno su serie continue. I simboli C e B nella sezione XI corrispondono ai suffissi C e I dei CSV. La lettera I nella Tabella IV identifica il metodo alternato.

- Dalla radice, python3 panel_tables.py confronta le 144 celle numeriche dei metodi e dei confronti con le sintesi salvate. L'opzione --write riscrive le righe delle due tabelle.
- Da experiments, python3 verifica.py ricontrolla 1344 tassi e le repliche condivise. python3 rianalisi.py ricalcola le sintesi e gli intervalli dai punteggi per pannello. Questi comandi usano solo i dati inclusi.
- Per rigenerare le nuove simulazioni vedere experiments/LEGGIMI.md. Il pacchetto contiene le funzioni utilizzate da EXP-091 e EXP-092 e le repliche storiche di EXP-086 in storico.csv. Il controllo GARCH separato è ripreso da EXP-086. Non sono inclusi i percorsi simulati grezzi. Per la riproduzione storica completa di EXP-086 valgono gli archivi esterni già descritti.
