# Criptovalute • EXP-080, EXP-081, EXP-082

Linux, Python 3.10 o successivo, stesso ambiente di EXP-077. Estrarre la cartella e aprire il terminale al suo interno. Con dipendenze già presenti basta

```bash
python3 -u avvia.py
```

Per installare eventuali dipendenze mancanti usare python3 -m pip install -r EXP080/requirements.txt. I dati finanziari sono inclusi. Nessun riferimento Hmin o GPU richiesto.

Tre processi principali avviano 8 worker ciascuno, 24 worker in totale. I thread delle librerie numeriche sono impostati a uno per processo. I messaggi di avanzamento vengono scritti anche in EXP080.log, EXP081.log ed EXP082.log. Mantenere aperto il terminale. Su Linux Ctrl+C interrompe il gruppo in primo piano. Per riprendere usare lo stesso comando, senza modificare codice o ambiente. Se un test è già completo il programma ricostruisce il report. Un blocco per cartella impedisce due esecuzioni concorrenti dello stesso test.

È possibile avviarli separatamente, per esempio python3 -u EXP081/run.py --workers 8. L'opzione --limite 16 esegue al massimo altri 16 lavori reali per test. Senza limite il programma prosegue fino al termine. --prova usa cartelle distinte per un collaudo tecnico ridotto, senza valore statistico. --solo-report rilegge i checkpoint senza avviare nuovi calcoli. Per EXP080 servono almeno due serie di sei anni complete, inclusa l'osservata, per ottenere le tabelle.

Inviare solo i tre archivi definitivi in EXP080/ris_EXP080/risultati_EXP080.zip e percorsi analoghi per 081 e 082. Conservare i checkpoint sul PC. Lo stato finale richiede finale=true in stato.json. I file con suffisso _parziale sono provvisori. Le stime iniziali dei tempi includono l'avvio dei processi.

## EXP-080 • Mercati

24.000 lavori. Serie al minuto allineate 2021–2025 rettificate per VXX e 2026 fino al 30 novembre, impronte verificate. Ogni anno riparte separatamente. Rendimenti ai gap azzerati. Si scartano 1200 rendimenti iniziali per entrambe le versioni, così il riscaldamento è comune e le partenze restano sulla griglia di EXP-079. Finestre di 9999 rendimenti con passo 200. La serie grezza osservata può quindi differire leggermente dai risultati precedenti.

Whittle incrociato pari/dispari, bin 5–2000, termine q. EWMA causale calcolata prima delle finestre usando solo i quadrati fino al minuto precedente, peso 0,04 e persistenza 0,96. I gap a zero entrano nella ricorsione. Per ogni anno una serie osservata e 3999 surrogate. Segno casuale per minuto comune ai nove strumenti. Le stesse inversioni si applicano ai due metodi poiché i quadrati e la scala EWMA sono invarianti ai segni. Il test richiede invarianza della distribuzione sotto tali inversioni. Un superamento non identifica da solo una sincronizzazione di H.

Analisi principale in principale.csv sulle tre medie di gruppo EWMA con Holm su tre test superiori. Media aritmetica delle r con segno e uguale peso per anno. Sei coppie cripto, venti miste, dieci altri asset. Il grezzo è un confronto separato. annuali.csv usa Holm sui 18 confronti per metodo. coppie.csv è esplorativo con Holm su 36 coppie per anno e metodo. Le famiglie non sono corrette congiuntamente. repliche.npz contiene r e gruppi sugli assi id (0 osservata), anno, metodo, coppia o gruppo. Anni già esplorati, nessuna pretesa di validazione prospettica.

## Simulazioni comuni a EXP-081 e 082

Nuovi semi distinti. Dodici condizioni con rho latente 0,90 o 0,99, ampiezza AR 0,10 o 0,15 e scenari gaussiano, volatilità comune, volatilità con salti. 48 finestre indipendenti per pannello. Quattro configurazioni di H come in EXP-078, costante 0,50, combinazioni bilanciate di 0,48 e 0,52 con correlazione zero, concordi o discordi. fGn con embedding circolante e 1024 campioni iniziali scartati. Scala lognormale con log-scala AR(1) 0,98, rumore 0,1. Salti comuni con probabilità 0,0005 e deviazione 8. Filtro AR a segno iniziale bilanciato con inversione in metà delle finestre a 500–4499 campioni dalla fine, scelta per mantenere l'inversione anche nella finestra breve. Semi condivisi fra le condizioni entro replica. Unità indipendente di analisi = replica. Il disegno non simula la sovrapposizione delle finestre finanziarie.

## EXP-081 • Calibrazione e verifica

7188 lavori, 599 basi per condizione. Prime 199 per calibrazione, altre 400 per verifica. Confronto Whittle grezzo ed EWMA. In test.csv matching usa lo scenario corrispondente e gauss trasferisce la soglia dallo scenario gaussiano a rho e ampiezza AR uguali. Valutare ciascun nullo separatamente. La quota di rigetti al 5% sul medesimo nullo stima i falsi positivi, quella sui regimi concordi o discordi stima la potenza. Test primario superiore sui concordi, secondari inferiore sui discordi e bilaterale sul modulo. P Monte Carlo con aggiunta di uno. IC Wilson al 95% condizionati alla calibrazione, senza includerne l'incertezza. Il trasferimento da gauss è una verifica di robustezza. Le simulazioni non calibrano direttamente i p-value finanziari di EXP-080.

## EXP-082 • Sensibilità

720 lavori con 60 nuove basi per condizione. Sette configurazioni appaiate. Base alpha 0,04 e 9999 rendimenti con bin 5–2000. Alternative alpha 0,02 e 0,08, finestre 4999 e 19999 con bin superiori 1000 e 4000, limite superiore 1000 e 3000 a lunghezza fissa. Il primo bin rimane 5. Cambiando lunghezza rimane circa costante il massimo in cicli/campione, varia il minimo. Le finestre sono annidate con fine comune e identico passato per EWMA. sensibilita.csv riporta differenze dalla base e intervalli bootstrap puntuali al 95% su 2000 ricampionamenti delle basi. Cercare riduzioni di |r| nei due nulli senza perdita di contrasto, definito come semidifferenza tra r concorde e discorde. Nessuna ottimizzazione automatica sui dati finanziari.
