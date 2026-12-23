# -*- coding: utf-8 -*-

# import matplotlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import deque
from multiprocessing import get_context
import numpy as np
import os

# matplotlib.use('Agg')

# === FLAG DI SALVATAGGIO ======================================================
BINARIO = False          # <<--- metti False per salvare in .txt come prima
COMPRESSO = False        # solo se BINARIO=True: usa np.savez_compressed
# ==============================================================================

PATH_RIS = 'ris_sh_mono/'
PATH_RIS = 'ris_finanza/'

PATH_RIS = 'ris_finanza_2021_2025_duka/'
PATH_RIS = 'ris_math_20-44/'
SEPARATORE = '_sequence_'
def salva(i, nome, lunghezze, lung, tao, key):
    # Assicura esistenza cartella di destinazione
    os.makedirs(PATH_RIS, exist_ok=True)

    steps = len(lunghezze)
    somma = np.fromiter((sum(d.values()) for d in lunghezze), dtype=np.int64, count=steps)
    tao_sorted = np.array(sorted(tao), dtype=np.int64)

    # costruisci matrice [len(tao) x steps]
    M = np.zeros((tao_sorted.size, steps), dtype=np.float64)
    for s in range(steps):
        if somma[s] == 0:
            continue
        d = lunghezze[s]
        # riempi solo le chiavi presenti
        for idx, k in enumerate(tao_sorted):
            v = d.get(int(k))
            if v:
                M[idx, s] = v / somma[s]

    basepath = f'{PATH_RIS}ris_{nome.split(SEPARATORE)[0]}-reverse.{nome.split(SEPARATORE)[1]}_{i}_{key}' if REVERSE else f'{PATH_RIS}ris_{nome}_{i}_{key}'
    if BINARIO:
        outpath = basepath + '.npz'
        if COMPRESSO:
            np.savez_compressed(outpath, tao=tao_sorted, M=M)
        else:
            np.savez(outpath, tao=tao_sorted, M=M)
    else:
        outpath = basepath + '.txt'
        with open(outpath, 'w') as fout:
            for row_k, row in zip(tao_sorted, M):
                fout.write(str(int(row_k)))
                fout.write('\t')
                fout.write('\t'.join(f'{val:.8f}' for val in row))
                fout.write('\n')

def nome(file):
    return file.split('.')[0].split('_', maxsplit=1)[1]

def scarta(censura, el):
    ris = False
    for c in censura:
        if c in el:
            ris = True
    return ris

# dati tutti i file step in una cartella eseguo il clustering
REVERSE = False
SHIFT = 10**1
INIZIO = 1
FINE = 10
PASSO = 1
#MAX_FREQUENZE = 40
STOP = 10**6
STEP = 10**4
SEPARATORE='_sequence_'

path = 'ch'
path = 'ch'
path='ch2'
path = 'serie_finanziarie_2022H2/ch2'
path = 'serie_finanziarie_2021_2025_duka/ch2'
path = 'ch2/'
FILTRO='.'


def main():
    files = os.listdir(path)
    #files_file = [f for f in files if os.path.isfile(os.path.join(path, f)) and 'TSC2' in f and '70' in f]
    #files_file = [f for f in files if os.path.isfile(os.path.join(path, f)) if FILTRO in f]
    files_file = [f for f in files if os.path.isfile(os.path.join(path, f))]
    threads_totali = max(1, os.cpu_count())
    ctx = get_context("fork")
    with ProcessPoolExecutor(max_workers=threads_totali, mp_context=ctx) as ex:
        futures = [ex.submit(partenza, ff) for ff in files_file]
        for f in as_completed(futures):
            try:
                f.result()
            except Exception as e:
                print(f"[ERRORE nel processo]: {e}")

def partenza(ff):
    lung = (list(range(INIZIO + 1, FINE, PASSO)) +
            list(range(INIZIO * 10, FINE * 10, PASSO * 10)) +
            list(range(INIZIO * 100, FINE * 100 + 1, PASSO * 100)))
    #lung=[70]
    fullpath = os.path.join(path, ff)
    differenze = compute_differenze_numpy(fullpath, lung)

    if REVERSE:
        for key in differenze:
            differenze[key]=differenze[key][::-1]

    for key in differenze:
        for i in range(len(differenze[key])):
            if differenze[key][i] == 0:
                differenze[key][i] = differenze[key][i - 1]

    lunghezze = {}
    for key in lung:
        lunghezze[key] = [{}]

    for key in lung:
        _worker_per_key(key, differenze[key], lung, ff)

def _worker_per_key(key, diff, lung, ff):
    lunghezze = [{}]
    produttore_e_consumatore(
        key,
        lunghezze,
        lung,
        diff,
        ff
    )

def load_scores_txt(filepath: str) -> np.ndarray:
    with open(filepath, 'r') as fin:
        it = (float(line.split()[-1]) for line in fin if line.strip())
        return np.fromiter(it, dtype=np.float64)

def _rolling_mean_centered(x: np.ndarray, k: int) -> np.ndarray:
    x = x.astype(np.float64, copy=False)
    c = np.concatenate((np.array([0], dtype=np.float64), np.cumsum(x, dtype=np.float64)))
    if k % 2 == 1:
        s = c[k:] - c[:-k]
        m = s / np.float64(k)
        return m.astype(np.float64, copy=False)
    else:
        k1 = k + 1
        s = c[k1:] - c[:-k1]
        half1 = k1 // 2
        left  = x[:-k]
        right = x[k:]
        s = s - np.float64(0.5)*left - np.float64(0.5)*right
        m = s / np.float64(k)
        return m.astype(np.float64, copy=False)

def compute_differenze_numpy(filepath: str, lung: list[int]) -> dict[int, list[int]]:
    x = load_scores_txt(filepath).astype(np.float64)
    N = x.size
    Kmax = max(lung)
    kernel_len_max = Kmax if (Kmax % 2 == 1) else (Kmax + 1)
    L_common = N - kernel_len_max + 1
    half_max = kernel_len_max // 2
    c_common = np.arange(half_max, half_max + L_common, dtype=np.int64)
    x_common = x[c_common]
    out: dict[int, np.ndarray] = {}
    for k in lung:
        m = _rolling_mean_centered(x, k)
        start = (len(m) - L_common) // 2
        m_use = m[start:start + L_common]
        d = np.sign(m_use - x_common).astype(np.int8)
        out[k] = d
    return out

def produttore_e_consumatore(l_finestra, lunghezze, lung, differenze, ff):
    try:
        shi = 0
        primo = True
        l = 0
        tao = set()
        for i in range(shi * SHIFT + 1, shi * SHIFT + STEP - lung[-1]):
            l += 1
            if differenze[i] and differenze[i - 1] == - differenze[i]:
                if primo:
                    primo = False
                else:
                    if l not in lunghezze[-1]:
                        lunghezze[-1][l] = 1
                        tao.add(l)
                    else:
                        lunghezze[-1][l] += 1
                l = 0
        shi += 1
        while shi * SHIFT + STEP - lung[-1] <= len(differenze):
            l = 0
            lunghezze.append({})
            for k in lunghezze[-2]:
                lunghezze[-1][k] = lunghezze[-2][k]
            primo = True
            ultimo = False
            i = (shi - 1) * SHIFT + 1
            while i < (shi - 1) * SHIFT + STEP - lung[-1] and not ultimo:
                l += 1
                if differenze[i] and differenze[i - 1] == - differenze[i]:
                    if primo:
                        primo = False
                    else:
                        if not ultimo:
                            if l not in lunghezze[-1]:
                                lunghezze[-1][l] = -1
                                tao.add(l)
                            else:
                                lunghezze[-1][l] -= 1
                    if i > shi * SHIFT:
                        ultimo = True
                    l = 0
                i += 1

            i = shi * SHIFT + STEP - lung[-1] - 1
            primo = True
            ultimo = False
            while i > shi * SHIFT and not ultimo:
                l += 1
                if differenze[i] and differenze[i - 1] == - differenze[i]:
                    if primo:
                        primo = False
                    else:
                        if not ultimo:
                            if l not in lunghezze[-1]:
                                lunghezze[-1][l] = 1
                                tao.add(l)
                            else:
                                lunghezze[-1][l] += 1
                    if i < (shi - 1) * SHIFT + STEP - lung[-1]:
                        ultimo = True
                    l = 0
                i -= 1
            shi += 1
        salva(STEP, ff, lunghezze, lung, tao, l_finestra)
    except Exception as e:
        print('errore', e)

if __name__ == "__main__":
    main()
