# Settlement of closed US landfills from satellite radar

Code, data and results for the paper *Closed landfills keep sinking: a national satellite radar survey of settlement at 109 closed municipal landfills in the United States* (Prajima Sapkota and Suyog Gautam).

## Main results

| Result | Value |
|---|---|
| Landfills with a usable radar signal | 109 of 162, in 28 states |
| Clearly sinking | 107 of 109 |
| Closed for at least 30 years and still sinking | 30 of 30 |
| Median rate | 10.8 mm/yr along the line of sight, about 14 mm/yr if vertical |
| Thickness and rate, inside landfills | correlation 0.65, positive at 85 of 85 |
| Thickness and rate, between landfills | correlation 0.28 |
| Slowing over five years | 11% |
| Another national map | similar order (0.77), but rates 40% lower |

## Quick start

Everything needed to recalculate the numbers and figures is in this repository. No login is needed.

```
pip install -r requirements.txt
cd code
python part8_final_numbers.py        # all measured numbers in the paper
python part9_figures.py              # Figures 1 to 5
python part10_supplement_figures.py  # supplementary figures
cd ../model
python model.py                      # settlement model
python 3_model_figure.py             # Figure 6
cd ../checks
python check_main_numbers.py         # separate recalculation of the main numbers
```

## Folders

- `code/`: notebooks `part0a` to `part7` go from the raw data to the result tables. Scripts `part8` to `part10` make the final numbers and figures. `site_notes.py` lists the landfills removed because they still take waste, and those with surface work.
- `model/`: the settlement model. Run the numbered scripts in order. `model.py` holds the model itself.
- `checks/`: a second, separate set of scripts that recalculates the main numbers, the comparison with the other national map, and the false alarms.
- `data/`: the result tables of each part, named after the part that made them.
- `results/`: final tables, figures, printed results and the aerial photo pages.

## Running the full chain

Put the notebooks in one folder and run them in order. You need your own free accounts:

- **Google Earth Engine** for parts 0b, 1, 5 and 6. Set `EE_PROJECT` in the settings cell to your own project.
- **NASA Earthdata** for parts 0a, 2 and 5. The notebook asks for the login when it runs, or reads `EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD` from the environment. Nothing is saved.

Part 7 needs one file downloaded by hand. The notebook says which one. Parts 3 to 7 print results for up to 116 landfills, because seven were removed later. Part 8 gives the final numbers.

## Units

Rates (`speed`) are in mm/yr along the radar line of sight, and sinking is positive. Multiply by 1.3 for vertical motion. Thickness (`depth`, `thick`) is in metres and is mostly a lower limit. Areas are in acres (`acres`, `outline_acres`).

## Data sources

EPA Landfill Methane Outreach Program database, NASA OPERA surface displacement (Sentinel-1), USGS 3D Elevation Program and National Elevation Dataset, USDA NAIP aerial photographs, Landsat, TerraClimate, OpenStreetMap (© OpenStreetMap contributors), CalRecycle landfill boundaries, and the displacement map of Samsonov and Tiampo (2027).

## Note on AI

The code was written with the help of Claude (Anthropic). `results/photo_reading.csv` was read from the photo pages with the same tool and was not checked independently.

## Licence

The code is under the MIT licence (see `LICENSE`). The input data keep the terms of their sources.
