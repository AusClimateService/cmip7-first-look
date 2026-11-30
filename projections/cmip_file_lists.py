"""CMIP file lists"""

model_to_project = {
    'UKCM2a-0-HH': 'CMIP7',
}
project_to_experiment = {
    'CMIP7': 'scen7-h',
}

cmip_files = {}
cmip_files['CMIP7'] = {}

# Precipitation
cmip_files['CMIP7']['pr'] = {}
cmip_files['CMIP7']['pr']['UKCM2a-0-HH'] = {}
cmip_files['CMIP7']['pr']['UKCM2a-0-HH']['r1i1p1f1'] = [
    '/g/data/lp01/CMIP7/CMIP/UKNCSP/UKCM2a-0-HH/historical/r1i1p1f1/glb/mon/pr/tavg-u-hxy-u/gr1.5/v20260826/pr_tavg-u-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_historical_r1i1p1f1_185001-202212.nc',
    '/g/data/lp01/CMIP7/ScenarioMIP/UKNCSP/UKCM2a-0-HH/scen7-h/r1i1p1f1/glb/mon/pr/tavg-u-hxy-u/gr1.5/v20261003/pr_tavg-u-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_scen7-h_r1i1p1f1_202201-210012.nc',
]
cmip_files['CMIP7']['pr']['UKCM2a-0-HH']['r2i1p1f1'] = [
    '/g/data/lp01/CMIP7/CMIP/UKNCSP/UKCM2a-0-HH/historical/r2i1p1f1/glb/mon/pr/tavg-u-hxy-u/gr1.5/v20260826/pr_tavg-u-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_historical_r2i1p1f1_185001-202112.nc',
    '/g/data/lp01/CMIP7/ScenarioMIP/UKNCSP/UKCM2a-0-HH/scen7-h/r2i1p1f1/glb/mon/pr/tavg-u-hxy-u/gr1.5/v20261006/pr_tavg-u-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_scen7-h_r2i1p1f1_202201-210012.nc',
]

# Surface air temperature
cmip_files['CMIP7']['tas'] = {}
cmip_files['CMIP7']['tas']['UKCM2a-0-HH'] = {}
cmip_files['CMIP7']['tas']['UKCM2a-0-HH']['r1i1p1f1'] = [
    '/g/data/lp01/CMIP7/CMIP/UKNCSP/UKCM2a-0-HH/historical/r1i1p1f1/glb/mon/tas/tavg-h2m-hxy-u/gr1.5/v20260826/tas_tavg-h2m-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_historical_r1i1p1f1_185001-202212.nc',
    '/g/data/lp01/CMIP7/ScenarioMIP/UKNCSP/UKCM2a-0-HH/scen7-h/r1i1p1f1/glb/mon/tas/tavg-h2m-hxy-u/gr1.5/v20261003/tas_tavg-h2m-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_scen7-h_r1i1p1f1_202201-210012.nc'
]
cmip_files['CMIP7']['tas']['UKCM2a-0-HH']['r2i1p1f1'] = [
    '/g/data/lp01/CMIP7/CMIP/UKNCSP/UKCM2a-0-HH/historical/r2i1p1f1/glb/mon/tas/tavg-h2m-hxy-u/gr1.5/v20260826/tas_tavg-h2m-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_historical_r2i1p1f1_185001-202112.nc',
    '/g/data/lp01/CMIP7/ScenarioMIP/UKNCSP/UKCM2a-0-HH/scen7-h/r2i1p1f1/glb/mon/tas/tavg-h2m-hxy-u/gr1.5/v20261006/tas_tavg-h2m-hxy-u_mon_glb_gr1.5_UKCM2a-0-HH_scen7-h_r2i1p1f1_202201-210012.nc',
]

