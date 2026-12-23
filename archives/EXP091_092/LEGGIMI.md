# EXP-091 e EXP-092

Avviare dalla cartella estratta su Linux con Python 3.11 o successivo, NumPy, pandas e SciPy.

    python3 avvia.py --workers 4
    python3 sintesi.py

Il primo comando salta i checkpoint presenti in cache. Usare una cartella cache vuota per rigenerare tutto. Per una prova usare --end 2. La sintesi richiede tutte le 199 basi. Non eseguire contemporaneamente due lavori sugli stessi indici. Le tabelle complete in risultati permettono anche di ripetere soltanto l'analisi con python3 rianalisi.py.

## Protocollo

Simulazione con lo stesso seme 20261222086 e la stessa costruzione di EXP-086. Unità indipendente di ricampionamento = indice di replica. Ogni pannello comprende 48 finestre indipendenti di 9999 rendimenti utili dopo 1024 iniziali. Innovazioni gaussiane condivise, rumore gaussiano frazionario, AR di modulo 0,10 con cambio di segno in metà delle finestre. Scenari gauss, vol e salti (quest'ultimo include anche la volatilità comune). Rho è il parametro delle innovazioni, non la correlazione osservata dopo le trasformazioni. Anche a rho zero restano componenti comuni. H costante 0,50 (C) o H bilanciati indipendenti 0,48 e 0,52 (I), concordi o discordi. EWMA causale sui quadrati, alfa 0,04.

EXP-091 usa sei rho, Whittle completo e alternato (split), ciascuno grezzo e normalizzato. Bin da 5 a 2000, frequenze pari e dispari incrociate nei due ordini, media delle due correlazioni. EXP-092 riprende i due rho di EXP-086 e aggiunge il confronto a parità di EWMA per local Whittle 250, due stimatori wavelet, DFA, variogramma (VAR) e media mobile (DMA2). Sono otto stimatori in due versioni. Non include Hmin e ibrido Hmin_VAR, che richiedono le curve di riferimento esterne, né GARCH_DMA2 che applica un altro filtro di volatilità. I metodi di confronto mantengono le impostazioni di EXP-086 senza riottimizzazione.

storico.csv contiene repliche.csv di risultati_EXP086.zip. Sono riutilizzati i quattro risultati Whittle e i sei concorrenti grezzi a rho 0,90 e 0,99. Per ogni pannello di EXP-092 è ricalcolata anche la statistica alternata normalizzata, verificando i quattro punteggi contro lo storico entro 1e-8. Le repliche delle due campagne a rho elevato coincidono e non costituiscono conferme indipendenti. Il generatore veloce sfrutta la linearità e riusa i due processi latenti. Il comando python3 veloce.py verifica le serie contro il generatore originale su una base a rho 0,75 nei tre scenari. Piccole differenze numeriche fra FFT sono attese.

## Tabelle

repliche contiene le correlazioni per pannello. In sintesi abs_C e abs_I sono medie dei moduli sui 199 pannelli, non moduli delle medie. FP e P sono proporzioni di falsi positivi e di rigetti sotto alternativa per ciascun nullo. pos è il test superiore sui concordi, neg quello inferiore sui discordi. Per ogni metodo, rho, scenario e nullo si usano le repliche 0–98 per calibrare e 99–198 per valutare. Test Monte Carlo al 5% con aggiunta di uno, equivalente a superare strettamente il quinto massimo dopo orientamento del segno. Le medie danno uguale peso alle celle. Non si trasferiscono soglie fra scenari.

differenze contiene A meno B. I limiti sono percentili puntuali 2,5 e 97,5 di 2000 bootstrap appaiati per replica con seme 20261223091. Si ricampionano separatamente calibrazione e test usando gli stessi indici fra scenari, rho e metodi, ristimando le soglie. Intervalli esplorativi senza correzione per confronti multipli. I quantili di coda su 99 basi possono essere instabili. Diversi tassi di falsi positivi limitano la lettura delle differenze di potenza. Nessuna inferenza su dati finanziari reali.

Verifica con python3 verifica.py. Versioni usate Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3. Per la produzione sono stati usati esperimenti.py --n 39 e avvia.py --start 39, con un checkpoint anticipato di EXP-092 (198, 0.90, vol) via generatore originale. avvia.py da solo rigenera tutte le basi con il generatore veloce.
