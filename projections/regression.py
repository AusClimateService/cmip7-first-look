"""Command line program for regression of CMIP data against GMST."""

import re
import argparse
import yaml
from pathlib import Path

import numpy as np
import xarray as xr
import cmdline_provenance as cmdprov


time_coder = xr.coders.CFDatetimeCoder(use_cftime=True)


def annual_aggregation(da):
    """Annual aggregation of monthly data"""

    da_annual = da.resample(time='YE-DEC').sum(dim='time', min_count=12, keep_attrs=True)
    years = da_annual.time.dt.year
    da_annual = da_annual.assign_coords(year=years).swap_dims({"time": "year"}).drop_vars("time")
    da_annual['season'] = 'Annual'

    return da_annual


def seasonal_aggregation(da):
    """Seasonal aggregation of monthly data"""

    da_seasonal = da.resample(time='QE-NOV').sum(dim='time', min_count=3, keep_attrs=True)    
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
        da_out['season'] = season
        da_out_list.append(da_out)

    return da_out_list


def temporal_aggregation(infiles, project):
    """Read and temporally aggregate precipitation data"""

    da_list = []
    for run_file_group in infiles:
        run = get_run(run_file_group[0], project)
        ds = xr.open_mfdataset(run_file_group, combine="nested", concat_dim="time", decode_times=time_coder)
        ds = ds.drop_duplicates(dim="time")
        ds = ds.sel(time=slice('1850-01-01', '2100-12-30'))
        ds['pr'] = ds['pr'] * 86400
        ds['pr'] = ds['pr'] * ds.time.dt.days_in_month
        ds['pr'].attrs['units'] = 'mm'
        da_annual = annual_aggregation(ds['pr'])
        da_seasonal_list = seasonal_aggregation(ds['pr'])
        da_aggregation = xr.concat([da_annual] + da_seasonal_list, dim='season')
        da_aggregation['run'] = run
        da_list.append(da_aggregation)
    da = xr.concat(da_list, dim='run')
    
    return da


def calc_annual_gmst(infiles, project):
    """Read surface temperature data and calculate annual global mean surface temperature timeseries"""

    da_list = []
    for run_file_group in infiles:
        run = get_run(run_file_group[0], project)
        ds = xr.open_mfdataset(run_file_group, combine="nested", concat_dim="time", decode_times=time_coder)
        ds = ds.drop_duplicates(dim="time")
        ds = ds.sel(time=slice('1850-01-01', '2100-12-30'))
    
        spatial_weights = np.cos(np.deg2rad(ds['lat']))
        gmst = ds['tas'].weighted(spatial_weights).mean(dim=('lat', 'lon'), keep_attrs=True)
    
        days_in_month = gmst['time'].dt.days_in_month
        temporal_weights = (
            days_in_month.groupby('time.year') / days_in_month.groupby('time.year').sum()
        )
        annual_gmst = (gmst * temporal_weights).groupby('time.year').sum(dim='time', keep_attrs=True)
        annual_gmst.name = 'gmst'
        annual_gmst['run'] = run
        da_list.append(annual_gmst)
    da = xr.concat(da_list, dim='run')
        
    return da


def linear_regression(da_pr, da_pr_ave, annual_gmst):
    """Perform linear regression."""

    pr_vs_gmst_list = []
    for run in da_pr['run'].values:
        da_pr_run = da_pr.sel(run=run)
        annual_gmst_run = annual_gmst.sel(run=run)
        pr_vs_gmst_run = da_pr_run.assign_coords(gmst=('year', annual_gmst_run.data)).swap_dims({'year': 'gmst'})
        pr_vs_gmst_list.append(pr_vs_gmst_run)
    pr_vs_gmst = xr.concat(pr_vs_gmst_list, dim="gmst")
    pr_vs_gmst = pr_vs_gmst.dropna(dim='gmst')

    fit = pr_vs_gmst.polyfit(dim='gmst', deg=1)
    slope = fit.polyfit_coefficients.sel(degree=1)
    slope_pct = (slope / da_pr_ave) * 100

    slope_pct = slope_pct.drop_vars('degree')
    slope_pct.name = 'slope_pct'

    slope.name = 'slope_raw'
    slope = slope.drop_vars('degree')

    output_ds = xr.merge([slope, slope_pct])

    output_ds['slope_raw'].attrs = {}
    output_ds['slope_raw'].attrs['units'] = 'mm / degC'
    output_ds['slope_raw'].attrs['standard_name'] = 'linear_regression_slope'
    output_ds['slope_raw'].attrs['long_name'] = 'linear regression slope for precipitation vs GMST'

    output_ds['slope_pct'].attrs = {}
    output_ds['slope_pct'].attrs['units'] = '% / degC'
    output_ds['slope_pct'].attrs['standard_name'] = 'linear_regression_slope'
    output_ds['slope_pct'].attrs['long_name'] = 'linear regression slope for precipitation vs GMST'

    return output_ds


def unpack_files(file_list, var, model, experiment):
    """Unpack the file list YAML file for a given variable and experiment."""

    with open(file_list, 'r') as reader:
        file_dict = yaml.load(reader, Loader=yaml.BaseLoader)

    hist_exp = 'esm-hist' if 'esm' in experiment else 'historical'
    hist_files = file_dict[var][hist_exp]
    future_files = file_dict[var][experiment]
    file_list_zipped = list(zip(hist_files, future_files))

    return file_list_zipped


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
    if esm:
        assert project == 'CMIP7'
        experiment = 'esm-scen7-h'
    else:
        project_to_experiment = {
            'CMIP7': 'scen7-h',
            'CMIP6': 'ssp370',
            'CMIP5': 'rcp85',
        }
        experiment = project_to_experiment[project]
    
    return project, model, experiment


def main(args):
    """Run the program."""

    project, model, experiment = get_details(args.file_list, esm=args.esm)

    pr_files = unpack_files(args.file_list, 'pr', model, experiment)
    da_pr = temporal_aggregation(pr_files, project)
    da_pr = da_pr.compute()
    da_pr_ave = da_pr.mean(dim=('run', 'year'), keep_attrs=True)

    tas_files = unpack_files(args.file_list, 'tas', model, experiment)
    annual_gmst = calc_annual_gmst(tas_files, project)
    annual_gmst = annual_gmst.compute()

    pr_vs_gmst = linear_regression(da_pr, da_pr_ave, annual_gmst)
    
    pr_vs_gmst.attrs['project'] = project 
    pr_vs_gmst.attrs['model'] = model
    pr_vs_gmst.attrs['experiment'] = experiment
    pr_vs_gmst.attrs['runs'] = ', '.join(da_pr['run'].values)
    history_log = cmdprov.new_log(code_url='https://github.com/AusClimateService/cmip7-first-look')
    pr_vs_gmst.attrs['history'] = history_log
    outfile = f'/g/data/xv83/dbi599/cmip7-first-look/regression/pr-vs-gmst_{project}_{model}_{experiment}.nc'
    pr_vs_gmst.to_netcdf(outfile)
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
        "--esm",
        action="store_true",
        default=False,
        help="Process ESM models (CMIP7 only)",
    )
    args = parser.parse_args()
    main(args)

