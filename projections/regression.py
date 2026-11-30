"""Command line program for regression of CMIP data against GMST."""

import argparse

import numpy as np
import xarray as xr

import cmip_file_lists


cmip_files = cmip_file_lists.cmip_files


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


def temporal_aggregation(model, project):
    """Read and temporally aggregate precipitation data"""

    runs = list(cmip_files[project]['pr'][model].keys())
    da_list = []
    for run in runs:
        infiles = cmip_files[project]['pr'][model][run]
        ds = xr.open_mfdataset(infiles, combine="nested", concat_dim="time")
        ds = ds.drop_duplicates(dim="time")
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


def calc_annual_gmst(model, project):
    """Read surface temperature data and calculate annual global mean surface temperature timeseries"""

    runs = list(cmip_files[project]['tas'][model].keys())
    da_list = []
    for run in runs:
        infiles = cmip_files[project]['tas'][model][run]
        ds = xr.open_mfdataset(infiles, combine="nested", concat_dim="time")
        ds = ds.drop_duplicates(dim="time")
    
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


def main(args):
    """Run the program."""

    project = cmip_file_lists.model_to_project[args.model]
    experiment = cmip_file_lists.project_to_experiment[project]

    da_pr = temporal_aggregation(args.model, project)
    da_pr = da_pr.compute()

    da_pr_ave = da_pr.mean(dim=('run', 'year'), keep_attrs=True)

    annual_gmst = calc_annual_gmst(args.model, project)
    annual_gmst = annual_gmst.compute()

    pr_vs_gmst = linear_regression(da_pr, da_pr_ave, annual_gmst)
    
    pr_vs_gmst.attrs['project'] = project 
    pr_vs_gmst.attrs['model'] = args.model
    pr_vs_gmst.attrs['experiment'] = experiment
    pr_vs_gmst.attrs['runs'] = ', '.join(da_pr['run'].values)
    
    outfile = f'/g/data/xv83/dbi599/cmip7-first-look/pr-vs-gmst_{project}_{args.model}_{experiment}.nc'
    pr_vs_gmst.to_netcdf(outfile)
    print(outfile)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description=__doc__,
        argument_default=argparse.SUPPRESS,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    models = list(cmip_file_lists.model_to_project.keys())
    parser.add_argument("model", type=str, choices=models, help="model name")
    args = parser.parse_args()
    main(args)

