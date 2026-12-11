# Assets of the cislunar 3D page

| file | what | source |
|---|---|---|
| `earth_day_4k.webp` | Earth day map, 4096×2048 | NASA Blue Marble Next Generation (topography and bathymetry, September 2004), copied from `~/launch/launch-page-template/docs/tex` |
| `earth_night_4k.webp` | Earth night lights, 4096×2048 | NASA Earth Observatory city lights, same folder |
| `earth_map_1k.webp` | site map base, 1024×512 | resampled from `earth_day_4k.webp` |
| `moon_2k.webp` | Moon, 2048×1024 | LROC WAC global mosaic, resampled from `~/ciscluar/cislunar-eye/web/assets/moon_4096.jpg` |
| `hipparcos.json` | 9,827 stars brighter than V 6.6 | ESA Hipparcos catalogue, packed by cislunar-eye (`STARDATA-LICENSE.txt`) |
| `stars.json` | constellation lines and star names | d3-celestial, BSD 3-clause (`STARDATA-LICENSE.txt`) |
| `../vendor/three` | three.js r170 and OrbitControls | MIT (`LICENSE`), copied from cislunar-eye |

`../data/ce6_ephem.json` is written by `scripts/c3d_export.py`.
