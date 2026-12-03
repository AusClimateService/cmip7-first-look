## Projections

Code for the general projections section of the paper.

### Maps

To create projection maps showing the multi-model mean change per degree of global warming:  
- Step 1: Create a file list for a given model (see `file_lists/`)
- Step 2: Run `regression.py` for that given model / file list to generate a regression file for that model
- Step 3: Run `projection_maps.ipynb` to read the regression files and plot the multi-model results
