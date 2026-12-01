"""Descarga y descomprime una tabla de EOS de stellarcollapse.org en eostables/.

    python scripts/get_eos_table.py            # LS180 (por defecto)
    python scripts/get_eos_table.py LS220

Tablas en el formato de O'Connor & Ott (2010). Necesita acceso a stellarcollapse.org.
"""
import bz2
import os
import shutil
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLES = {
    "LS180": "LS180_234r_136t_50y_analmu_20091212_SVNr26.h5",
    "LS220": "LS220_234r_136t_50y_analmu_20091212_SVNr26.h5",
    "LS375": "LS375_234r_136t_50y_analmu_20091212_SVNr26.h5",
}


def main():
    name = (sys.argv[1] if len(sys.argv) > 1 else "LS180").upper()
    fname = TABLES[name]
    outdir = os.path.join(ROOT, "eostables")
    os.makedirs(outdir, exist_ok=True)
    h5 = os.path.join(outdir, fname)
    if os.path.exists(h5):
        print(f"ya existe {h5}")
        return
    url = f"https://stellarcollapse.org/EOS/{fname}.bz2"
    tmp = h5 + ".bz2"
    print(f"descargando {url} ...")
    urllib.request.urlretrieve(url, tmp)
    print("descomprimiendo ...")
    with bz2.open(tmp, "rb") as fi, open(h5, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    os.remove(tmp)
    print(f"tabla en {h5} ({os.path.getsize(h5) / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
