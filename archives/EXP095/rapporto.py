import pandas as pd
d=pd.read_csv('risultati/sintesi.csv')
print("""# EXP-095 · Ritardi tra canali e calibrazione di Whittle

23 dicembre 2026 · Simulazione successiva alla v12

**La griglia alternata con EWMA conserva molto meglio la calibrazione inferiore quando compare un ritardo fisso fra le componenti gaussiane.** A ρ = 0,99 e ritardo di un campione, la frequenza media di falsi positivi inferiori passa dal 5% al 30,86% sulla griglia completa e al 4,72% sull’alternata. A 100 campioni è rispettivamente 81,87% e 6,02%. La differenza alternata meno completa è −75,85 punti percentuali (IC puntuale appaiato al 95% da −79,90 a −71,80).

La soglia a ritardo zero resta invariata per ogni metodo, ρ e scenario di disturbo. Le due code sono test separati. Una correlazione nulla elevata a ritardo zero può dare una soglia inferiore anch’essa elevata. Quando il ritardo riduce la correlazione sotto H costante, il test può interpretare questa riduzione come evidenza di discordanza.

## Trasferimento della soglia a ρ = 0,99

Medie dei tre scenari. C indica griglia completa e A alternata nelle tabelle. FP+ e FP− sono le percentuali di falsi positivi superiori e inferiori con H costante. P+ è la potenza percentuale sui concordi mantenendo la soglia a ritardo zero.

| Caso | FP+ C | FP+ A | FP− C | FP− A | P+ C | P+ A |
|---|---:|---:|---:|---:|---:|---:|""")
def table(r,cols):
 for c,g in d[(d.rho==r)&(d.scenario=='media')].groupby('caso',sort=False):
  print('|'+c+'|'+''.join((f'{x:.3f}' if col=='abs_C' else f'{100*x:.2f}').replace('.',',')+'|' for col in cols for x in g[col]))
table('0.99',['FP0_pos','FP0_neg','P0_pos'])
print("""
Il 6,02% dell’alternata a 100 campioni comprende 4,71% nel gaussiano, 8,67% con volatilità comune e 4,66% con salti. La media nasconde quindi deviazioni locali. Per la griglia completa i valori sono 45,60%, 100% e 100%. Con ritardo mobile, anche l’alternata raggiunge il 13,44% nella coda superiore. EXP-094 cambiava la distribuzione dei disturbi, mentre qui si cambia l’allineamento dei segnali. I due risultati riguardano rischi diversi.

## Ricalibrazione sul ritardo effettivo

Medie equiponderate sui sei ρ e tre scenari. Prime due colonne numeriche in unità di correlazione, poi potenze percentuali con soglia specifica del caso. La media dei moduli riguarda H costante. Il 5% medio per coda è garantito per costruzione dalla calibrazione integrata sullo stesso caso.

| Caso | Media moduli C | Media moduli A | P+ C | P+ A | P− C | P− A |
|---|---:|---:|---:|---:|---:|---:|""")
table('media',['abs_C','P_pos','P_neg'])
print("""
La differenza nel trasferimento della soglia non equivale a una superiorità in potenza con calibrazione corretta. A ρ = 0,99 e ritardo 100, ricalibrando, le potenze sui concordi sono 77,92% e 78,64%, sui discordi 100% e 83,35%.

## Disegno e limiti

Sei correlazioni delle innovazioni prima del ritardo (0, 0,25, 0,50, 0,75, 0,90 e 0,99), tre scenari di EXP-091 e dieci casi. Si riutilizzano gli stessi 199 indici di replica e le stesse innovazioni fra le condizioni. Ogni pannello comprende 48 segmenti indipendenti di 9.999 rendimenti utili dopo 1.024 campioni iniziali. Whittle sui bin 5–2000 con EWMA causale di guadagno 0,04 per entrambe le griglie. Nullo principale H = 0,50, alternative concordi o discordi a 0,48 e 0,52. Per il modulo si considera anche il nullo B con etichette bilanciate.

Si trasla soltanto il secondo rumore gaussiano frazionario prima di volatilità comune, salti comuni e autoregressione. Si usa la preistoria dell’immersione circolante, senza riciclare la coda della finestra osservata. Non si simula uno sfasamento degli orologi che trasli anche i disturbi. I ritardi fissi sono espressi in campioni e hanno verso unico. Il caso mobile impone 0, 10 e 0 campioni nei tre terzi della finestra. Ripete e salta campioni alle transizioni e modifica quindi anche la dipendenza marginale. Il caso filtro applica al secondo canale il passa-tutto (0,45 + z⁻¹)/(1 + 0,45 z⁻¹), lasciando il primo invariato. Si tratta di due controlli esplorativi.

Si integrano tutte le ripartizioni in 99 pannelli di calibrazione e 100 di test. Per ogni indice di test si esclude lo stesso indice dalla calibrazione. Se K dei 198 candidati sono almeno altrettanto estremi, la probabilità di rigetto è la probabilità ipergeometrica di estrarne al massimo quattro su 99. Gli intervalli usano il jackknife appaiato per indice, ricalcolando le soglie, e l’approssimazione normale senza correzione multipla. Gli estremi osservati non garantiscono gli stessi tassi su nuovi dati. Non si dimostra un risultato generale per fasi arbitrarie.

## Verifiche

35.820 combinazioni pannello-caso, 71.640 righe di punteggi per i due metodi. Scarto massimo a ritardo zero rispetto a EXP-091 inferiore a 2,4 × 10⁻⁹. Le 72 potenze di EXP-093 coincidono entro 10⁻¹². Secondo calcolo combinatorio su 2.160 tassi. Controllo dei dieci segnali su una replica con FFT complessa e ricorsione diretta del filtro, errore massimo inferiore a 5 × 10⁻¹⁵. Vedere LEGGIMI.md per riprodurre le analisi.""")
