# Examples

| Dataset | Description |
|---|---|
| [`synthetic_pulse`](synthetic_pulse) | Pulse from the east, in incoherent noise |
| [`synthetic_coherent_noise`](synthetic_coherent_noise) | The same pulse, in coherent noise from another direction |
| [`dia_sboom`](dia_sboom) | Sonic boom at array DIA, the Netherlands |
| [`biduct`](biduct) | Microbaroms at IMS station I48TN, Tunisia (data not included) |

Compile the programs first (`./configure` and `make`). The scripts use `python/array_process.py`,
which needs Python 3.9 or later with ObsPy, pandas and lxml. Then:

```
./run_example.sh dia_sboom                    # all algorithms
./run_example.sh dia_sboom timefisher tdoa    # some of them
./run_example.sh -n dia_sboom                 # only print the commands
```

The output is written to `<dataset>/results/<method>/`, including the log. The previous output of
that method is removed first.

## Settings

The settings of a dataset are in its `config.sh`. A general setting is used by all algorithms. To
use another value for one of them, put its name in front:

```bash
overlap='95'
ccts_overlap='50'
```

Other options of `array_process.py` can be given with `options`, for all algorithms or for one:

```bash
ccts_options='--sponge 1.5 --no-bestbeam'
freqfisher_options='--octave 3 --pxpy'
```

## Notebooks

`python_interface.ipynb` runs the algorithms on the `dia_sboom` data from Python, without files in
between. Run `make python` and `pip install -e python` in the main folder first.

`explore_dia_sboom.ipynb` and `explore_biduct.ipynb` show the results interactively: scroll through the detections of `timefisher`,
or click in a time-frequency plot of `freqfisher` to see the Fisher ratio as a function of slowness. It
also works with NetCDF files of `timefisherCDF` and `freqfisher`. It needs the packages ipympl and
ipywidgets.

## Add a dataset

Make a folder with a `config.sh`. The paths in it are relative to that folder.
