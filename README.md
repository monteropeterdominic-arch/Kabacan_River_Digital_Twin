# Kabacan River Digital Twin

An interactive 3D digital twin of the Kabacan River catchment (664 km², Cotabato, Mindanao) built for the **SuperMap GIS Contest 2026 (Application Analysis)**. It explains why river turbidity tripled between two water-quality sampling dates (2 and 10 December 2026): a storm on the Mt. Apo slopes on 3 December fell on wet soil, raised river flow, and washed sediment down to the sampling stations.

**Open the twin:** https://monteropeterdominic-arch.github.io/kabacan_river_digital_twin/ (served from `docs/`).

**Map sheets (A3):** [Storm erosion and hotspots](docs/maps/Map1_Storm_Erosion_Hotspots.pdf) · [People and the river](docs/maps/Map2_People_and_the_River.pdf)

![Storm erosion map](docs/maps/Map1_Storm_Erosion_Hotspots.jpg)

## What is inside

| Part | Method |
|---|---|
| Catchment and streams | SuperMap iDesktopX: Fill Sink → Flow Direction → Flow Accumulation → Stream Grid → Stream Order (Strahler) → Stream to Line → Snap Pour Point → Watershed |
| Storm erosion index | SuperMap Raster Algebra (RUSLE-style C × K × LS × rain) |
| Drivers of erosion | SuperMap Geographical Detector, Hot Spot Analysis (Gi*), Geographically Weighted Regression on a 1 km grid |
| People and buildings | OpenStreetMap buildings/roads/land use, WorldPop 2020; SuperMap Kernel Density, K-Means, Buffer and Intersect |
| Rain, flow, satellites | CHIRPS, Open-Meteo, GloFAS, Sentinel-1/2, Landsat 9 |

## Key results

- Slope explains most of the spatial pattern of the erosion index (Geographical Detector q = 0.79); slope together with storm rain reaches q = 0.84.
- 59 erosion hotspot cells, all on the upper Mt. Apo slopes (east of 125.18°E).
- GWR (R² = 0.94): cropland raises erosion significantly in the middle catchment (125.02–125.22°E).
- About 142,600 people (WorldPop 2020) live in the catchment; 213 OSM buildings stand within 200 m of the main channel.

The erosion index is a relative ranking, not soil loss in tonnes. Rain, runoff and river flow for the storm are model estimates.

## Data credits

Copernicus DEM GLO-30; ESA WorldCover 2021; Sentinel-2 cloudless 2023 by EOX IT Services GmbH (CC BY-NC-SA 4.0); Copernicus Sentinel-1/2 data 2026; Landsat 9 (USGS); CHIRPS v3; Open-Meteo; GloFAS (Copernicus EMS); SoilGrids 2.0 (ISRIC, CC BY 4.0); WorldPop (CC BY 4.0); © OpenStreetMap contributors (ODbL). 3D with three.js, 2D map with Leaflet.
