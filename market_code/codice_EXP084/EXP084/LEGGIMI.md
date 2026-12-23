# EXP-084 • Whittle incrociato con EWMA sulle serie finanziarie 2021–2026

Linux, Python 3.10+ e stesso ambiente di EXP-080. Prezzi inclusi. Estrarre la directory EXP084 e aprire il terminale al suo interno.

```bash
python3 -u run.py --workers 12
```

12 worker anche omettendo il parametro. Se occorre installare le dipendenze usare python3 -m pip install -r requirements.txt. Il lavoro è più oneroso di EXP-080 perché la banda più larga usa fino a 8000 frequenze. Prevedere memoria per processi paralleli e spazio per 24000 checkpoint. Se necessario riprendere con meno worker.

- --limite 24 esegue altri 24 lavori reali, poi salva un report parziale. Ripetere senza limite per continuare. Le stime temporali delle prime iterazioni sono instabili.
- Ctrl+C interrompe. Rilanciare lo stesso comando, nella stessa directory e ambiente. Evitare modifiche al codice. I checkpoint completi vengono riutilizzati.
- --solo-report rilegge i checkpoint a programma fermo. Solo gli id completi sui sei anni entrano nei report, a partire dall'osservata e almeno una surrogata.
- --prova usa solo osservata e una surrogata per anno, in una cartella separata. Il risultato della prova è privo di valore statistico.
- Dopo 24000/24000 inviare ris_EXP084/risultati_EXP084.zip. Conservare checkpoint e config.json. Controllare che stato.json riporti finale=true.

## Protocollo

Ogni anno usa i prezzi originali di EXP-080, VXX rettificato, 2026 fino al 30 novembre. Orari comuni, rendimenti ai gap azzerati, EWMA causale con alpha 0,04, passo 200 e riscaldamento minimo di 1200 rendimenti. Ogni anno riparte separatamente. Stesso seed 20261222080 e stessi generatori per anno e id di EXP-080. L'id 0 è l'osservata. Le 3999 surrogate per anno cambiano casualmente i segni minuto per minuto in modo comune ai nove strumenti. La scala EWMA rimane invariata. L'esecuzione non dipende dai risultati o dai checkpoint di EXP-080.

Tre configurazioni con estremi finali coincidenti, 385, 383, 380, 383, 379 e 340 finestre rispettivamente. Le finestre brevi partono 10000 osservazioni più tardi delle lunghe. Whittle incrociato pari/dispari, banda dal bin 5 al limite incluso.

| Etichetta | Prezzi | Bin massimo |
|---|---:|---:|
| 10000_2000 | 10000 | 2000 |
| 10000_4000 | 10000 | 4000 |
| 20000_8000 | 20000 | 8000 |

controllo_EXP080 riproduce il metodo EWMA originale includendo anche le prime 50 finestre brevi di ciascun anno. È escluso dai confronti appaiati. I bin massimi 4000 e 8000 corrispondono circa alla stessa frequenza relativa. Il bin minimo fisso cambia frequenza fisica con la lunghezza.

## Analisi esplorativa

principale.csv riporta le medie delle r con segno entro ciascun gruppo (6 cripto, 20 miste, 10 altre coppie), con uguale peso ai sei anni. annuali.csv e coppie.csv dettagliano gli anni. differenze.csv analizza i delta delle medie di gruppo sulle medesime surrogate, per estensione della banda a 10000 prezzi, aumento della lunghezza alla banda relativa 40% ed effetto combinato rispetto alla base. Ogni delta è la seconda configurazione meno la prima nell'ordine della tabella.

Per ogni statistica il p superiore è (1 + numero di surrogate almeno pari al dato osservato) / 4000. Holm per metodo e Holm congiunto sulle tre configurazioni appaiate. Le famiglie congiunte sono 9 test principali, 54 annuali, 108 per ciascun anno sulle coppie e 9 sulle differenze, separatamente. I test sulle differenze valutano incrementi rispetto alla randomizzazione dei segni, non la superiorità di uno stimatore in accuratezza. La validità inferenziale richiede invarianza alle inversioni di segno. Questi periodi sono già stati esplorati. Un eventuale superamento può riflettere altre dipendenze temporali.

repliche.npz conserva gli assi id, anno, metodo, coppia (r) oppure gruppo (gruppi), con le rispettive etichette.
