"""Command line program for regression of CMIP data against GMST."""

import re
import argparse
import yaml
from pathlib import Path

import numpy as np
import xarray as xr
import cmdline_provenance as cmdprov

historical_experiments = ['historical', 'esm-hist']
future_experiments = ['rcp85', 'ssp370', 'ssp585', 'scen7-h', 'esm-scen7-h']
time_coder = xr.coders.CFDatetimeCoder(use_cftime=True)


def annual_aggregation(da):
    """Annual aggregation of monthly data"""

    variable = da.name
    if variable == 'pr':
        da_annual = da.resample(time='YE-DEC').sum(dim='time', min_count=12, keep_attrs=True)
    elif variable == 'tas':
        da_mean = da.resample(time='YE-DEC').mean(dim='time', keep_attrs=True)
        da_count = da.resample(time='YE-DEC').count(dim='time')
        da_annual = da_mean.where(da_count >= 12)
    else:
        raise ValueError(f'no annual aggregation defined for {variable} variable')
    years = da_annual.time.dt.year
    da_annual = da_annual.assign_coords(year=years).swap_dims({"time": "year"}).drop_vars("time")
    da_annual['year'].attrs = {}
    da_annual['season'] = 'Annual'

    return da_annual


def seasonal_aggregation(da):
    """Seasonal aggregation of monthly data"""

    variable = da.name
    if variable == 'pr':
        da_seasonal = da.resample(time='QE-NOV').sum(dim='time', min_count=3, keep_attrs=True)
    elif variable == 'tas': 
        da_mean = da.resample(time='QE-NOV').mean(dim='time', keep_attrs=True)
        da_count = da.resample(time='QE-NOV').count(dim='time')
        da_seasonal = da_mean.where(da_count >= 3)
    else:
        raise ValueError(f'no seasonal aggregation defined for {variable} variable')
    months = da_seasonal.time.dt.month
    da_out_dict = {}
    da_out_dict['DJF'] = da_seasonal.sel({'time': months.isin([2])}).isel(time=slice(0, -1))
    da_out_dict['MAM'] = da_seasonal.sel({'time': months.isin([5])})
    da_out_dict['JJA'] = da_seasonal.sel({'time': months.isin([8])})
    da_out_dict['SON'] = da_seasonal.sel({'time': months.isin([11])})
    da_out_list = []
    for season, da_out in da_out_dict.items():
        years = da_out.time.dt.year
        da_out = da_out.assign_coords(year=years).swap_dims({"time": "year"}).drop_vars("time")
        da_out['year'].attrs = {}
        da_out['season'] = season
        da_out_list.append(da_out)

    return da_out_list


def unit_conversion(da):
    """Unit conversion"""

    variable = da.name
    long_name = da.attrs['long_name']
    standard_name = da.attrs['standard_name']

    if variable == 'pr':
        assert da.attrs['units'] == 'kg m-2 s-1'
        da = da * 86400
        da = da * da.time.dt.days_in_month
        da.attrs['units'] = 'mm'
    elif variable == 'tas':
        assert da.attrs['units'] == 'K'
        da = da - 273.15
        da.attrs['units'] = 'degC'
    else:
        raise ValueError(f'no unit handling available for {variable} variable')

    da.name = variable
    da.attrs['long_name'] = long_name
    da.attrs['standard_name'] = standard_name

    return da


def temporal_aggregation(infiles, variable, project, experiment):
    """Read and temporally aggregate precipitation data"""

    da_list = []
    for run_file in infiles:
        run = get_run(run_file, project)
        ds = xr.open_dataset(run_file, decode_times=time_coder)
        try:
            ds = ds.drop_vars('height')
        except ValueError:
            pass
        ds = ds.drop_duplicates(dim='time')
        ds = ds.sel(time=slice('1850-01-01', '2100-12-30'))
        years = ds['time'].dt.year.values
        if (experiment in historical_experiments) and (years[0] > 1865):
            print(f'Skipping {run_file}: starts late at year {years[0]}')
            continue
        elif (experiment in future_experiments) and (years[-1] < 2097):
            print(f'Skipping {run_file}: ends early at year {years[-1]}')
            continue
        da = unit_conversion(ds[variable])
        da_annual = annual_aggregation(da)
        da_seasonal_list = seasonal_aggregation(da)
        da_aggregation = xr.concat([da_annual] + da_seasonal_list, dim='season')
        da_aggregation['run'] = run
        da_list.append(da_aggregation)
    da = xr.concat(da_list, dim='run')
    
    return da


def unpack_files(file_list, var, model, experiment):
    """Unpack the file list YAML file for a given variable and experiment."""

    with open(file_list, 'r') as reader:
        file_dict = yaml.load(reader, Loader=yaml.BaseLoader)

    infiles = file_dict[var][experiment]

    return infiles


def get_run(file_path, project):
    """Get the run from the file name."""

    run_pattern = {
        'CMIP7': r'r\d+i\dp\df\d',
        'CMIP6': r'r\d+i\dp\df\d',
        'CMIP5': r'r\d+i\dp\d',
    }
    file_name = Path(file_path).name
    match = re.search(run_pattern[project], file_name)
    assert match, f'Could not extract run from file name: {file_name}'
    run = match.group()
    
    return run 


def get_details(file_list, esm=False):
    """Get details from the name of the file list file"""

    file_list_path = Path(file_list)
    project, model = file_list_path.name.split('.')[0].split('_')
    
    return project, model


def main(args):
    """Run the program."""

    project, model = get_details(args.file_list)

    infiles = unpack_files(args.file_list, args.variable, model, args.experiment)
    da_timeseries = temporal_aggregation(infiles, args.variable, project, args.experiment)
    da_timeseries = da_timeseries.compute()
    run_list = ', '.join(da_timeseries['run'].values)
    da_timeseries = da_timeseries.mean(dim='run', keep_attrs=True)

    ds = da_timeseries.to_dataset(name=args.variable)
    ds.attrs['project'] = project 
    ds.attrs['model'] = model
    ds.attrs['experiment'] = args.experiment
    ds.attrs['runs'] = run_list
    ds.attrs['description'] = 'Ensemble mean timeseries for a given model and experiment'
    history_log = cmdprov.new_log(code_url='https://github.com/AusClimateService/cmip7-first-look')
    ds.attrs['history'] = history_log
    outfile = f'/g/data/xv83/dbi599/cmip7-first-look/timeseries/{args.variable}-timeseries_{project}_{model}_{args.experiment}.nc'
    ds.to_netcdf(outfile)
    print(outfile)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description=__doc__,
        argument_default=argparse.SUPPRESS,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "file_list",
        type=str,
        help="file list for a given model (YAML file named CMIP?_<model>.yml)"
    )
    parser.add_argument(
        "variable",
        type=str,
        help="variable to process"
    )
    parser.add_argument(
        "experiment",
        type=str,
        choices=historical_experiments + future_experiments,
        help="experimenet to process"
    )
    args = parser.parse_args()
    main(args)

