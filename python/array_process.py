#!/usr/bin/env python
"""
Python driver program for various array processing routines

.. module:: array_process

:author:
    Jelle Assink (jelle.assink@knmi.nl)

:copyright:
    2021, Jelle Assink

:license:
    This code is distributed under the terms of the
    GNU General Public License, Version 3
    (https://www.gnu.org/licenses/gpl-3.0.en.html)
"""
import argparse
import os
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from obspy import Stream, UTCDateTime, read_inventory

from waveforms.metadata import (df_to_ascii, get_gain, inv_to_df,
                                select_inventory)
from waveforms.waveform import get_data

# The Fortran programs are in the parent directory of this script
BIN_DIR = Path(__file__).resolve().parent.parent

# Longer time spans are processed in parts of one day
MAX_SPAN = 24*3600

DESCRIPTIONS = {
    'ccts': 'Cross-correlation Trace Stacking (CCTS)',
    'freqfisher': 'FK Fisher',
    'tdoa': 'Time Delay of Arrival (TDOA)',
    'timefisher': 'Time-domain Fisher',
    'tfreqfisher': 'FK+ Fisher',
    'timefisherCDF': 'Time-domain Fisher (NetCDF)',
}

# Output file of each program, if it is not <method>.dat
OUTPUT_FILES = {'freqfisher': 'freqfisher.nc', 'timefisherCDF': 'timefisher.nc'}

# Programs with NetCDF output, that only read SAC files
NETCDF_METHODS = list(OUTPUT_FILES)

# Programs that can write the best beam
BESTBEAM_METHODS = ['ccts', 'tdoa', 'timefisher', 'timefisherCDF']


def main(argv):
    # Keep the messages of this script and of the programs in the right order,
    # also if they are written to a log file
    sys.stdout.reconfigure(line_buffering=True)

    proc = process_cli(argv)
    print('')
    print('='*40)
    print(' --- Array Processing Wrapper Script ---')
    print('='*40)
    print('')

    program = find_program(proc.method)
    inv = get_inventory(proc)

    runs = []
    n_failed = 0
    for t0, t1 in time_spans(proc.starttime, proc.endtime):
        print(f'Processing timespan {t0} - {t1}')
        if t1 - t0 < proc.binsize:
            print(' - Shorter than the time bin, skipped')
            continue

        clock = time.perf_counter()
        st = get_data({'local': proc.data_root}, inventory=inv,
                      starttime=t0, endtime=t1)
        st = prepare_data(st, inv, proc, t0, t1)
        t_prepare = time.perf_counter() - clock
        if len(st) == 0:
            print(' - No data, skipped')
            continue

        print(f'\n{st}\n')
        run = array_processing(st, inv, proc, program, t0)
        if run is None:
            n_failed += 1
            continue
        run.update(starttime=t0, t_prepare=t_prepare,
                   t_data=max(tr.stats.npts*tr.stats.delta for tr in st))
        runs.append(run)
        print_run(proc.method, run)

    print_statistics(proc.method, runs)
    if n_failed > 0:
        sys.exit(f'ERROR: {proc.method} failed for {n_failed} time span(s)')


# Array processing

def find_program(method):
    """
    Return the path of the Fortran program in the parent directory
    """
    program = BIN_DIR / method
    if not os.access(program, os.X_OK):
        sys.exit(f'ERROR: {program} not found. Run ./configure and make in '
                 f'{BIN_DIR} first.')
    print(f' - Using {program}')
    return program


def build_command(proc, program, stationtable, data_files):
    """
    Return the command as a list of arguments
    """
    window = [proc.binsize, proc.overlap]
    grid = [*(proc.theta or []), *(proc.c_trace or []), proc.grid_type]
    bands = proc.freq[:3]
    if len(proc.freq) > 3:
        bands.append(int(proc.freq[3]))   # number of frequencies to average

    beam_options = [] if proc.bestbeam else ['--no-bestbeam']
    sponge_options = []
    if proc.sponge:
        sponge_options.append(f'--sponge={proc.sponge}')
    if proc.sponge_n:
        sponge_options.append(f'--sponge-n={proc.sponge_n}')
    pxpy_options = ['--pxpy'] if proc.pxpy else []

    options = []
    if proc.method == 'ccts':
        oversampling = 1
        args = [*window, oversampling, *grid, proc.grid_return]
        options = beam_options + sponge_options

    elif proc.method == 'freqfisher':
        args = [*window, *bands, *grid, proc.grid_return]
        options = pxpy_options + sponge_options
        if proc.octave:
            options.append(f'--octave={proc.octave}')

    elif proc.method == 'tdoa':
        args = [*window, proc.tdoa_interpolation]
        options = beam_options + (['--robust'] if proc.robust else [])

    elif proc.method == 'tfreqfisher':
        args = [*window, *bands]

    elif proc.method == 'timefisher':
        args = [*window, *grid, proc.grid_return]
        options = beam_options + sponge_options

    elif proc.method == 'timefisherCDF':
        args = [*window, *grid, proc.grid_return]
        # The band of the filter is needed for the theoretical array response
        band_options = [f'--band={proc.freq[0]:g}/{proc.freq[1]:g}']
        options = beam_options + band_options + pxpy_options + sponge_options

    if proc.method not in NETCDF_METHODS:
        args.append('sac')

    cmd = [program, stationtable, *args, *data_files, *options]
    return [str(item) for item in cmd]


def array_processing(st, inv, proc, program, t0):
    """
    Run one of the programs. Returns its run time, or None if it failed
    """
    label = int(t0.timestamp)
    output = Path(OUTPUT_FILES.get(proc.method, f'{proc.method}.dat'))
    bestbeam = Path('bestbeam.sac')
    write_beam = proc.bestbeam and proc.method in BESTBEAM_METHODS

    stationtable = export_stationtable(st, inv, proc, t0)
    if stationtable is None:
        return None
    data_files = export_datafiles(st)
    if proc.method == 'tfreqfisher':
        td_file = Path(f'{proc.timedomain_detector_method}_{label}.dat')
        if not td_file.exists():
            print(f' - ERROR: {td_file} not found')
            return None
        shutil.copyfile(td_file, 'timefisher.dat')

    # Output of an earlier run should not be taken for output of this one
    output.unlink(missing_ok=True)
    if write_beam:
        bestbeam.unlink(missing_ok=True)

    print(f' - {DESCRIPTIONS[proc.method]} analysis...')
    cmd = build_command(proc, program, stationtable, data_files)
    if proc.verbose:
        print(' '.join(cmd))

    cpu = cpu_time()
    clock = time.perf_counter()
    status = subprocess.run(cmd).returncode
    run = {'t_run': time.perf_counter() - clock, 't_cpu': cpu_time() - cpu}

    if status != 0 or not output.exists():
        print(f' - ERROR: {proc.method} failed (exit status {status})')
        return None

    results_file = f'{proc.method}_{label}{output.suffix}'
    print(f' - Writing output to [ {results_file} ]')
    output.replace(results_file)
    if write_beam and bestbeam.exists():
        bestbeam.replace(f'bestbeam_{label}.sac')
    return run


# Run-time statistics

def cpu_time():
    """
    CPU time of all programs that were run so far, summed over the cores (s)
    """
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def print_run(method, run):
    print(f' - Run time of {method}: {run["t_run"]:.2f} s '
          f'({run["t_cpu"]/run["t_run"]:.1f} cores in use, '
          f'{run["t_data"]/run["t_run"]:.0f} x faster than real time)\n')


def print_statistics(method, runs):
    """
    Table with the run time per time span, plus the totals
    """
    if not runs:
        return

    def line(label, data, prepare, run, cpu):
        return (f' {label:<20s} {data/3600:9.2f} {prepare:12.2f} {run:12.2f} '
                f'{cpu:12.2f} {cpu/run:7.1f} {data/run:12.0f}')

    keys = ['t_data', 't_prepare', 't_run', 't_cpu']
    header = (f' {"Start time":<20s} {"Data [h]":>9s} {"Prepare [s]":>12s} '
              f'{"Run [s]":>12s} {"CPU [s]":>12s} {"Cores":>7s} '
              f'{"x real time":>12s}')

    print(f'Run-time statistics of {method}')
    print('-'*len(header))
    print(header)
    for run in runs:
        print(line(run['starttime'].strftime('%Y-%m-%dT%H:%M:%S'),
                   *(run[key] for key in keys)))

    if len(runs) > 1:
        print('-'*len(header))
        print(line('Total', *(sum(run[key] for run in runs) for key in keys)))
        t_run = [run['t_run'] for run in runs]
        print(f' Run time per time span: mean {np.mean(t_run):.2f} s, '
              f'min {min(t_run):.2f} s, max {max(t_run):.2f} s')
    print('')


# Data preparation

def time_spans(t0, t1):
    """
    Split a period in days. The last part can be shorter
    """
    while t0 < t1:
        yield t0, min(t0 + MAX_SPAN, t1)
        t0 += MAX_SPAN


def export_datafiles(st):
    """
    Function to write files for array processing as SAC files
    """
    data_files = []
    for tr in st:
        fid = f'{tr.id}.SAC'
        tr.write(fid, 'SAC')
        data_files.append(fid)
    return data_files


def export_stationtable(st, inv, proc, t0):
    """
    Wrapper function to export inventory to stationtable

    The table has the elements in st only, in the same order as the data files.
    Returns None if they do not match, e.g. if a sensor was replaced that day
    """
    invs = select_inventory(st, inv, starttime=t0, endtime=st[0].stats.endtime)
    df = inv_to_df(invs, compute_offset=True)
    if len(df) != len(st):
        print(f' - ERROR: {len(st)} data files, but {len(df)} channels in the '
              f'inventory for this time span')
        return None
    fid_stationtable = f'{proc.name}.dat'
    df_to_ascii(df, fid_stationtable, print_offset=True)
    return fid_stationtable


def get_inventory(proc):
    """
    Return inventory, excluding the channels to be skipped
    """
    inv = read_inventory(proc.inventory)
    for item in proc.skip_elements or []:
        (net, sta, loc, cha) = item.split('.')
        inv = inv.remove(network=net, station=sta, location=loc, channel=cha)
    return inv


def prepare_data(st, inv, proc, t0, t1):
    """
    Return merged, filtered and resampled data between t0 and t1
    """
    st = trim_stream(st, t0, t1)
    if len(st) == 0:
        return st

    print(' - Merging data...')
    for tr in st:
        tr.data = tr.data.astype(np.float64)
    st.merge(fill_value='interpolate')
    st.sort(keys=['station', 'starttime'])

    print(' - Detrending data...')
    st.detrend()

    fmin, fmax = proc.freq[:2]
    if proc.deconvolution == 'response':
        print(' - Deconvolving instrument response and filtering data '
              f'[{fmin:.2f} - {fmax:.2f}] Hz')
        st.attach_response(inv)
        st.remove_response(pre_filt=[0.9*fmin, fmin, fmax, 1.1*fmax])

    else:
        if proc.deconvolution == 'gain':
            print(' - Correcting for instrument gain...')
            for tr in st:
                try:
                    gain = get_gain(inv, tr, starttime=t0, endtime=t1)
                except (AttributeError, IndexError):
                    sys.exit(f'ERROR: no gain for {tr.id} in the inventory')
                tr.data *= 1.0/gain
        print(f' - Filtering data [{fmin:.2f} - {fmax:.2f}] Hz')
        st.filter('bandpass', corners=4, zerophase=True,
                  freqmin=fmin, freqmax=fmax)

    if proc.sampling_rate:
        print(f' - Resampling data to {proc.sampling_rate:g} Hz...')
        for tr in st:
            if tr.stats.sampling_rate != proc.sampling_rate:
                tr.interpolate(proc.sampling_rate, method='linear')

    if proc.normalize:
        st.normalize()

    return align_starttimes(st)


def trim_stream(st, t0, t1):
    """
    Function to trim dataset to start and end time, without traces that have
    less than two samples
    """
    stt = Stream()
    for tr in st:
        trt = tr.slice(t0, t1 - tr.stats.delta)
        if trt.stats.npts > 1:
            stt.append(trt.copy())
    return stt


def align_starttimes(st):
    """
    The programs assume that all files start at the same time
    """
    t0 = max(tr.stats.starttime for tr in st)
    late = [tr.id for tr in st if tr.stats.starttime == t0]
    if any(t0 - tr.stats.starttime > 0.5*tr.stats.delta for tr in st):
        print(f' - WARNING: not all data start at the same time. Using data '
              f'from {t0}, the start of {", ".join(late)}')
        st.trim(starttime=t0)
    return st


# Command line

def comma_list(s):
    return [item.strip() for item in s.split(',')]


def parameter_list(s):
    return [float(item) for item in s.split('/')]


def process_cli(argv):
    parser = argparse.ArgumentParser()

    # Required arguments
    parser.add_argument('-n', '--name', required=True,
        type=str, metavar='Array name'
        )
    parser.add_argument('-m', '--method', required=True,
        type=str, choices=list(DESCRIPTIONS)
        )
    parser.add_argument('-inv', '--inventory', required=True,
        type=str, metavar='StationXML inventory (.xml)'
        )
    parser.add_argument('-st', '--starttime', required=True,
        type=UTCDateTime, metavar='Start time (ObsPy compatible string)'
        )
    parser.add_argument('-et', '--endtime', required=True,
        type=UTCDateTime, metavar='End time (ObsPy compatible string)'
        )
    parser.add_argument('-bs', '--binsize', required=True,
        type=float, metavar='Time-bin (s)'
        )
    parser.add_argument('-ov', '--overlap', required=True,
        type=int, metavar='Overlap window (%%)'
        )
    parser.add_argument('-fr', '--freq', required=True,
        type=parameter_list, metavar='fmin/fmax (td) or fmin/fmax/fstep/fav (fd)'
        )
    parser.add_argument('-dr', '--data_root', required=True,
        type=str, metavar='Root directory SDS structure'
        )

    # Optional arguments
    parser.add_argument('-th', '--theta',
        nargs='?', type=parameter_list, metavar='th_min/th_max/dth'
        )
    parser.add_argument('-ct', '--c_trace',
        nargs='?', type=parameter_list, metavar='c_min/c_max/dc'
        )
    parser.add_argument('-gt', '--grid_type',
        nargs='?', type=str, choices=['tele','local','square'],
        help='square: give px_min/px_max/dpx with '
             '-th= and py_min/py_max/dpy with -ct=, in s/m'
        )
    parser.add_argument('-gr', '--grid_return',
        nargs='?', type=str, choices=['max','all']
        )
    parser.add_argument('-el','--skip_elements',
        nargs='?', type=comma_list,
        metavar='Stations to skip: <NET.STA.LOC.CHAN>,<NET.STA.LOC.CHAN>'
        )
    parser.add_argument('-decon', '--deconvolution',
        nargs='?', type=str, choices=['gain','response','none'],
        default='gain', const='gain',
        help='gain (default), response, or none for data that are already in '
             'physical units. The data are always filtered between fmin and fmax'
        )
    parser.add_argument('-fs', '--sampling_rate',
        nargs='?', type=float,
        metavar='Sample rate of processing (Hz)'
        )
    parser.add_argument('-ti', '--tdoa_interpolation',
        nargs='?', type=int, default=1,
        metavar='Interpolation factor of cross-correlation function for TDOA'
        )
    parser.add_argument('-tdm', '--timedomain_detector_method',
        nargs='?', type=str, choices=['ccts', 'tdoa', 'timefisher']
        )
    parser.add_argument('--normalize', default=False,
                        action=argparse.BooleanOptionalAction)

    parser.add_argument('--bestbeam', default=True,
                        action=argparse.BooleanOptionalAction,
                        help='Write the best beam as SAC file (timefisher, '
                             'timefisherCDF, ccts and tdoa)')

    parser.add_argument('--sponge', type=float, metavar='X',
                        help='Add beams around the slowness grid, up to X times '
                             'its largest slowness (all but tdoa and tfreqfisher)')
    parser.add_argument('--sponge-n', type=int, metavar='N',
                        help='Number of sponge beams along px and py')

    parser.add_argument('--pxpy', action='store_true',
                        help='Also write the Fisher ratio on a regular (px,py) grid '
                             '(timefisherCDF and freqfisher)')

    parser.add_argument('--octave', type=int, metavar='N',
                        help='Use 1/N octave bands, instead of bands that are fstep x fav '
                             'wide (freqfisher only)')

    parser.add_argument('--robust', action='store_true',
                        help='Leave out sensor pairs with a time lag that does not '
                             'fit a plane wave (tdoa only)')

    parser.add_argument('-v', dest='verbose', action='store_true')
    args = parser.parse_args(argv)
    check_arguments(parser, args)
    return args


def check_arguments(parser, args):
    """
    Check the arguments that are only needed for some of the methods
    """
    if args.endtime <= args.starttime:
        parser.error('-et must be later than -st')

    if args.method in ('freqfisher', 'tfreqfisher'):
        if len(args.freq) != 4:
            parser.error(f'{args.method} needs -fr fmin/fmax/fstep/fav')
    elif len(args.freq) < 2:
        parser.error(f'{args.method} needs -fr fmin/fmax')

    if args.method not in ('tdoa', 'tfreqfisher'):
        for option, value in (('-th', args.theta), ('-ct', args.c_trace)):
            if value is None or len(value) != 3:
                parser.error(f'{args.method} needs {option} min/max/step')
        if args.grid_type is None:
            parser.error(f'{args.method} needs -gt')
        if args.grid_return is None:
            parser.error(f'{args.method} needs -gr')

    if args.method == 'tfreqfisher' and args.timedomain_detector_method is None:
        parser.error('tfreqfisher needs -tdm')

    for item in args.skip_elements or []:
        if item.count('.') != 3:
            parser.error(f'-el {item}: should be NET.STA.LOC.CHAN')


if __name__ == "__main__":
    main(sys.argv[1:])
