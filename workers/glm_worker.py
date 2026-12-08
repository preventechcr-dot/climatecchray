#!/usr/bin/env python3
"""
Climatecch — detector de rayos con el satélite GOES-19 (instrumento GLM, NOAA).

Descarga los archivos públicos GLM-L2-LCFA de NOAA en AWS (cubren Centroamérica y se
publican cada 20 segundos), busca los destellos dentro del radio de cada ubicación
registrada y los envía al plugin. Cada destello se guarda con su hora exacta, posición,
distancia, energía y área; el plugin descarta duplicados, así que repetir un periodo no
genera registros dobles.

Requisitos (una vez):   python3 -m pip install --user h5py numpy

Uso normal (cada 5 minutos; continúa desde el último archivo procesado, hasta 6 h atrás):
    python3 glm_worker.py URL_API CLAVE_GLM

Recuperar un periodo pasado (hora local de Costa Rica, UTC-6 salvo que indique --utc-offset):
    python3 glm_worker.py URL_API CLAVE_GLM --desde "2026-11-30 17:00" --hasta "2026-12-01 03:00"
    (también acepta solo la fecha: --desde 2026-11-30 --hasta 2026-12-01 → del 30 a las 00:00 al 1 a las 23:59)

URL_API y CLAVE_GLM están en WordPress → Climatecch → Ajustes / Instalación y ayuda.
"""
import argparse, json, math, os, sys, time, urllib.request, urllib.parse, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone

try:
    import h5py, numpy as np
except ImportError:
    sys.exit("Falta h5py/numpy:  python3 -m pip install --user h5py numpy")

BUCKET = os.environ.get("CLIMATECCH_GLM_BUCKET", "https://noaa-goes19.s3.amazonaws.com")
UA = "Climatecch-GLM/2.0"
LIVE_LOOKBACK_MIN = 20      # primera ejecución sin cursor
MAX_CATCHUP_H = 6           # si GitHub se retrasa, se recupera desde el cursor hasta 6 h atrás (sin perder descargas)
MAX_BACKFILL_H = 36         # límite de seguridad por ejecución de recuperación
WORKERS = 8                 # descargas en paralelo


def http(url, data=None, headers=None, timeout=40, tries=3):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, **(headers or {})})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(1.5 * (k + 1))


def list_keys(hour):
    prefix = hour.strftime("GLM-L2-LCFA/%Y/%j/%H/")
    keys, token = [], None
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    while True:
        q = {"list-type": "2", "prefix": prefix}
        if token:
            q["continuation-token"] = token
        root = ET.fromstring(http(f"{BUCKET}/?{urllib.parse.urlencode(q)}"))
        keys += [k.text for k in root.findall(".//s3:Contents/s3:Key", ns)]
        nt = root.find(".//s3:NextContinuationToken", ns)
        if nt is None:
            return keys
        token = nt.text


def start_time(key):
    s = key.split("_s")[1][:13]            # ..._s20263351400200_e…  → 2026, día 335, 14:00:20
    return datetime.strptime(s, "%Y%j%H%M%S").replace(tzinfo=timezone.utc)


def read_var(f, name):
    if name not in f:
        return None
    v = f[name]
    raw = v[()]
    fill = v.attrs.get("_FillValue")
    isfill = (raw == np.ravel(fill)[0]) if fill is not None else np.zeros(np.shape(raw), bool)
    if v.attrs.get("_Unsigned") in (b"true", "true") and raw.dtype.kind == "i":
        raw = raw.view(raw.dtype.str.replace("i", "u"))
    sf = float(np.ravel(v.attrs.get("scale_factor", [1.0]))[0])
    off = float(np.ravel(v.attrs.get("add_offset", [0.0]))[0])
    a = np.asarray(raw, dtype="float64") * sf + off
    a[isfill] = np.nan
    return a


def parse_local(txt, tz, end=False):
    """Acepta «2026-11-30», «2026-11-30 17:00», «2026-11-30 17», «30/11/2026 17:00», «2026-11-30T17:00».
    Solo fecha: desde = 00:00 · hasta = 23:59 de ese día."""
    t = " ".join(str(txt).strip().replace("T", " ").split())
    for fmt, date_only in (("%Y-%m-%d %H:%M", False), ("%Y-%m-%d %H:%M:%S", False), ("%Y-%m-%d %H", False), ("%Y-%m-%d", True),
                           ("%d/%m/%Y %H:%M", False), ("%d/%m/%Y %H", False), ("%d/%m/%Y", True), ("%d-%m-%Y %H:%M", False), ("%d-%m-%Y", True)):
        try:
            d = datetime.strptime(t, fmt)
        except ValueError:
            continue
        if date_only and end:
            d = d.replace(hour=23, minute=59)
        return d.replace(tzinfo=tz).astimezone(timezone.utc)
    sys.exit(f"No se entiende la fecha «{txt}». Use AAAA-MM-DD o AAAA-MM-DD HH:MM, por ejemplo 2026-11-30 o 2026-11-30 17:00.")


def haversine(lat1, lon1, lat2, lon2):
    r = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = p2 - p1, np.radians(lon2 - lon1)
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * r * np.arcsin(np.sqrt(a))


def process(key, locs, lat0, lon0, radius):
    """Devuelve los destellos de un archivo dentro del radio de cada ubicación."""
    data = http(f"{BUCKET}/{key}", timeout=60)
    import io
    with h5py.File(io.BytesIO(data), "r") as f:
        la, lo = read_var(f, "flash_lat"), read_var(f, "flash_lon")
        en, ar = read_var(f, "flash_energy"), read_var(f, "flash_area")
        off = read_var(f, "flash_time_offset_of_first_event")
    base = start_time(key).timestamp()
    if la is None or not len(la):
        return []
    ok = ~np.isnan(la) & ~np.isnan(lo)
    out = []
    box = radius / 111.0 + 0.05
    for i in range(len(locs)):
        m = ok & (np.abs(la - lat0[i]) < box) & (np.abs(lo - lon0[i]) < box / max(0.2, math.cos(math.radians(lat0[i]))))
        if not m.any():
            continue
        idx = np.where(m)[0]
        d = haversine(lat0[i], lon0[i], la[idx], lo[idx])
        for j, dk in zip(idx, d):
            if dk > radius:
                continue
            t = base + (float(off[j]) if off is not None and not np.isnan(off[j]) and abs(off[j]) < 120 else 0.0)
            out.append({
                "location_id": int(locs[i]["id"]), "ts": round(t, 2),
                "lat": round(float(la[j]), 4), "lon": round(float(lo[j]), 4), "dist_km": round(float(dk), 2),
                # flash_energy viene en julios; se envía en femtojulios (fJ) para que sea legible
                "energy_fj": round(float(en[j]) * 1e15, 1) if en is not None and not np.isnan(en[j]) else None,
                "area_km2": round(float(ar[j]) / 1e6, 1) if ar is not None and not np.isnan(ar[j]) else None,
            })
    return out


def main():
    ap = argparse.ArgumentParser(description="Detector de rayos GOES-19 GLM para Climatecch")
    ap.add_argument("api"); ap.add_argument("key")
    ap.add_argument("--desde", help='Inicio de la recuperación, hora local: "AAAA-MM-DD HH:MM"')
    ap.add_argument("--hasta", help='Fin de la recuperación, hora local (por defecto: ahora)')
    ap.add_argument("--utc-offset", type=float, default=-6.0, help="Diferencia de la hora local con UTC (Costa Rica: -6)")
    a = ap.parse_args()

    sep = "&" if "?" in a.api else "?"
    hdr = {"X-Worker-Key": a.key, "Content-Type": "application/json"}
    def report(**extra):
        try:
            http(f"{a.api}{sep}action=glm_ingest", headers=hdr, data=json.dumps({"strikes": [], **extra}).encode(), tries=2)
        except Exception:
            pass
    try:
        info = json.loads(http(f"{a.api}{sep}action=glm_locations", headers=hdr))
    except Exception as e:
        sys.exit(f"No se pudo conectar con WordPress ({e}). Revise el secret CLIMATECCH_API_URL, la clave del detector "
                 f"y que el firewall del hosting no bloquee las solicitudes de GitHub.")
    locs = info.get("locations") or []
    radius = float(info.get("radius_km") or 50)
    if not locs:
        return print("Sin ubicaciones activas en el plugin.")
    lat0 = np.array([float(l["lat"]) for l in locs]); lon0 = np.array([float(l["lon"]) for l in locs])

    now = datetime.now(timezone.utc)
    tz = timezone(timedelta(hours=a.utc_offset))
    if a.desde:
        since = parse_local(a.desde, tz)
        until = min(parse_local(a.hasta, tz, end=True), now) if a.hasta and a.hasta.strip() else now
        if until <= since:
            sys.exit("«hasta» debe ser posterior a «desde».")
        if until - since > timedelta(hours=MAX_BACKFILL_H):
            # En lugar de fallar, procesa los primeros 36 h e indica desde dónde continuar.
            until = since + timedelta(hours=MAX_BACKFILL_H)
            nxt = until.astimezone(tz).strftime("%Y-%m-%d %H:%M")
            print(f"El periodo supera {MAX_BACKFILL_H} h: se procesan las primeras {MAX_BACKFILL_H} h. "
                  f"Para continuar, ejecute de nuevo con «desde» = {nxt}.")
        mode = "recuperacion"
    else:
        # Continúa desde el último archivo procesado (cursor guardado en WordPress), aunque GitHub haya retrasado la ejecución.
        since, mode = now - timedelta(minutes=LIVE_LOOKBACK_MIN), "live"
        cur = info.get("cursor")
        if cur:
            c = datetime.strptime(cur, "%Y-%m-%d %H:%M:%S").replace(tzinfo=timezone.utc) - timedelta(seconds=1)
            since = max(min(c, since), now - timedelta(hours=float(info.get("max_catchup_h") or MAX_CATCHUP_H)))
        until = now

    hours, h = [], since.replace(minute=0, second=0, microsecond=0)
    while h <= until:
        hours.append(h); h += timedelta(hours=1)
    keys, list_ok = [], False
    for h in hours:
        try:
            keys += list_keys(h); list_ok = True
        except Exception as e:
            print("No se pudo listar", h.isoformat(), e)
    keys = sorted(k for k in keys if k.endswith(".nc") and since <= start_time(k) <= until)
    if not keys and mode == "live" and hours and not list_ok:
        report(mode=mode, errors=1, error="NOAA no respondió al listar los archivos GLM")
        sys.exit("No se pudo consultar el archivo de NOAA (GOES-19). Se reintentará en la próxima ejecución.")
    print(f"{mode}: {len(keys)} archivos GLM entre {since:%Y-%m-%d %H:%M} y {until:%Y-%m-%d %H:%M} UTC · {len(locs)} ubicaciones · radio {radius:g} km")

    found, errors, t0, failed, last_err = [], 0, time.time(), set(), None
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(process, k, locs, lat0, lon0, radius): k for k in keys}
        for n, fu in enumerate(as_completed(futs), 1):
            try:
                found += fu.result()
            except Exception as e:
                errors += 1; failed.add(futs[fu]); last_err = f"{futs[fu].rsplit('/', 1)[-1]}: {e}"
                print("Error en", futs[fu].rsplit("/", 1)[-1], e)
            if mode != "live" and n % 300 == 0:
                print(f"  {n}/{len(keys)} archivos · {len(found)} destellos · {time.time() - t0:.0f} s")
    # Cursor = último archivo procesado sin huecos; si un archivo falló, la próxima ejecución lo reintenta.
    cursor = None
    for k in keys:
        if k in failed:
            break
        cursor = start_time(k).strftime("%Y-%m-%d %H:%M:%S")

    sent = 0
    for i in range(0, max(1, len(found)), 2000):         # lotes para no exceder el tamaño de la solicitud
        chunk = found[i:i + 2000]
        if not chunk and sent:
            break
        last = i + 2000 >= len(found)
        r = json.loads(http(f"{a.api}{sep}action=glm_ingest", headers=hdr,
                            data=json.dumps({"strikes": chunk, "files": len(keys), "mode": mode, "errors": errors, "error": last_err,
                                             **({"cursor": cursor} if last and cursor else {})}).encode()))
        sent += int(r.get("inserted") or 0)
    print(f"Listo: {len(found)} destellos dentro del radio, {sent} nuevos registrados, {errors} archivos con error.")


if __name__ == "__main__":
    main()
