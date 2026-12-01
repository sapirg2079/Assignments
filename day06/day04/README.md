# Day 06 Flask Growth Analysis

This Day 06 assignment extends the Flask growth analysis app from Day 04. Upload time and optical density measurements to calculate the average growth rate, find the highest measured OD600, and plot the growth curve.

## What I added

- **Highlighted CSV upload instructions.** I added a step-by-step guide with the exact header row, the expected order of measurements, and the minimum data needed for the average growth rate and phase detection.
- **A separate guide to the CSV columns.** I split out the definitions of `time_hours` and `od600` so they are easy to find. The two panels sit side by side on wider screens and stack on smaller screens.
- **Explanations next to the results.** I added the formula and units for **Average Growth Rate** and explained how **Max Yield** is selected from all the OD600 readings. The app still uses the first and last measurements to calculate the average rate.
- **Automatic phase estimates on the graph.** I added colored bands and a legend with time ranges for possible lag, exponential growth, possible stationary phase, and post-peak decline when the data support those labels.
- **An explanation of the exponential fit.** I added a note below the graph that explains why the app uses linear regression on `ln(OD600)` to identify the exponential segment.

## CSV format

Save the file as a plain-text, comma-separated CSV encoded in UTF-8 without a byte order mark. In Excel, use **Save As** and select a comma-delimited CSV format. Changing a workbook's extension to `.csv` leaves it in Excel format.

Use exactly two columns with the header row `time_hours,od600`. Use numeric values with a period as the decimal separator. Enter one measurement per row in increasing time order, with no duplicate times.

| Column | Meaning |
| --- | --- |
| `time_hours` | Time of the measurement in hours. |
| `od600` | Optical density measured at 600 nm. The app uses it as an estimate of culture density. |

- **Average growth rate and graph** require at least two measurements at different times.
- **Exponential phase detection** needs at least four consecutive measurements with positive OD600 that fit an exponential trend. A valid file can still produce a graph with no shaded phases.
- The app sets no maximum number of rows. Large files are subject to the server's upload limits and available memory.

### Example CSV

```csv
time_hours,od600
0,0.100
1,0.200
2,0.400
3,0.800
```

This example gives an average growth rate of approximately **0.233 OD/hr**, a Max Yield of **0.800 OD**, and an exponential phase from **0 to 3 hours**.

## Reading the results

| Result | Calculation and interpretation |
| --- | --- |
| **Average Growth Rate (OD/hr)** | `(last OD600 − first OD600) / (last time − first time)`. It describes the net change per hour across the measured interval. |
| **Max Yield (OD)** | The highest measured `od600` value anywhere in the file. The peak may occur before the final row. |

### How the graph estimates growth phases

Taking the natural logarithm of positive OD600 values turns an exponential trend into an approximately straight line. The app uses linear regression on `ln(OD600)` against `time_hours` to find a rising interval with a strong fit and consistent slopes. The fitted slope estimates the specific growth rate in inverse hours. The app uses that slope to select the exponential interval and displays the endpoint average described above in the results card.

| Graph label | What the measurements suggest |
| --- | --- |
| **Possible lag** | A slow or flat rise at the start of the measurements. |
| **Exponential** | A sustained rise that is approximately linear after taking `ln(OD600)`. |
| **Possible stationary** | Little change in OD600 near the observed peak after exponential growth. |
| **Post-peak decline** | At least two consecutive decreases after the peak. Confirming cell death requires a separate viability measurement. |

The bands mark estimated ranges. The spacing of the measurements limits how precisely the boundaries can be located.

## Run locally

From the `day06/day04` directory, install the dependencies and start Flask.

```bash
python -m pip install Flask matplotlib
python app.py
```

Open `http://127.0.0.1:5000` and upload [examples/data.csv](examples/data.csv) to see a curve with phase estimates, or [examples/test1_fixed.csv](examples/test1_fixed.csv) to see how the app displays zero OD600 readings.

## Run the tests

The existing tests cover growth calculations, peaks before the final measurement, plot creation, malformed inputs, and smoothing of isolated dips.

```bash
python -m pip install pytest
python -m pytest -v
```

## Project files

| Path | Role |
| --- | --- |
| `app.py` | Flask routes, file uploads, and results rendering. |
| `growth_anlysis.py` | CSV analysis, phase estimation, and plot generation. |
| `templates/index.html` | Upload form, guidance panels, results, and growth curve. |
| `test_growth_anlysis.py` | Unit tests for the analysis functions. |
| `uploads/` | Uploaded input files. |
| `static/` | Generated growth curve image. |
