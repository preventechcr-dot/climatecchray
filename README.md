# Climatecch · detector de rayos GOES-19

Registra cada descarga eléctrica detectada por el satélite GOES-19 (NOAA) cerca de las ubicaciones de Climatecch.

1. Suba este contenido a un repositorio **público** de GitHub (los minutos de Actions son gratuitos en repositorios públicos; aquí no hay claves).
2. Settings → Secrets and variables → Actions → New repository secret:
   - `CLIMATECCH_API_URL`: WordPress → Climatecch → Instalación y ayuda, sección 6.
   - `CLIMATECCH_GLM_KEY`: la clave del detector que aparece en esa misma sección.
3. Actions → «Climatecch · detector de rayos GOES-19 GLM» → Enable / Run workflow.

Recuperar una tormenta pasada: Run workflow con *desde* y *hasta* en hora local (AAAA-MM-DD HH:MM), máximo 36 h por ejecución.
