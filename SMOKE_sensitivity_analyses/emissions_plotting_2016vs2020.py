#import necessary libraries
import xarray as xr
from netCDF4 import Dataset, MFDataset, num2date
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Proj
import geopandas as gpd

# ------------------------------------------------------------------------------------------------------------------------------------

# Loading data for anaysis of SMOKE processed CONUS January 2016 emissions from 2020 version RWC

# ------------------------------------------------------------------------------------------------------------------------------------

rwc_2020_new_surg =  xr.open_dataset('../SMOKE_sensitivity_analyses/2020_new_surrogates_avg.nc')
rwc_2016 = xr.open_dataset('../SMOKE_sensitivity_analyses/baseline_2016_01_rwc_averaged.nc')

def add_pm25(dataset):
    # Extract variables representing PM2.5 components
    pm25_components = ['PAL', 'PCA', 'PEC', 'PFE', 'PH2O', 'PK', 'PMG', 'PMN', 'PMOTHR', 'PNCOM', 'PNH4', 'PNO3', 'POC', 'PSI', 'PSO4', 'PTI']
    pm25_concentrations = dataset[pm25_components]

    # Sum up the concentrations along the specified dimensions (if necessary)
    # Access the variables you want to sum
    #PSO4', 'PNO3', 'POC', 'PEC', 'PNH4',
    dataset['PM25_total'] = pm25_concentrations.variables[pm25_components[0]]
    for component in pm25_components[1:]:
        dataset['PM25_total'].values += pm25_concentrations.variables[component].values

            
    # Sum the emissions for each grid cell across the variables
    #pm25_total = var1+ var2 + var3 + var4 + var5
    # Optionally, you can add attributes to the new variable to provide metadata
    dataset['PM25_total'].attrs['long_name'] = 'PM25_total'
    dataset['PM25_total'].attrs['units'] = 'g/s'
    dataset['PM25_total'].attrs['var_desc'] = 'Total PM2.5 concentration'
    return dataset

rwc_2020_new_surg = add_pm25(rwc_2020_new_surg)
rwc_2016 = add_pm25(rwc_2016)

seconds_in_a_day = 24 * 60 * 60  # Number of seconds in a day
days_in_month = 31  # Approximate days in a month (adjust if necessary)
seconds_in_a_month = seconds_in_a_day * days_in_month
grams_to_tons = 1 / 1_000_000  # Conversion factor from grams to tons
gps_to_tons = seconds_in_a_month * grams_to_tons
rwc_2020_new_surg['PM25_total_tons'] = rwc_2020_new_surg['PM25_total'] * gps_to_tons
rwc_2016['PM25_total_tons'] = rwc_2016['PM25_total'] * gps_to_tons

import geopandas as gpd
from shapely.geometry import Polygon
import numpy as np

# Projection parameters
proj_params = {'proj': 'lcc',
               'lat_1': 33,
               'lat_2': 45,
               'lon_0': -97,
               'lat_0': 40}

# Coordinates of the origin
xorig = -2292000
yorig = -1584000

# Number of grid cells in x and y directions
num_cells_x = 1155
num_cells_y = 726

# Size of each grid cell (in meters)
cell_size = 4000  # 4km

# Generate grid coordinates using NumPy
x_coords = np.linspace(xorig, xorig + cell_size * num_cells_x, num_cells_x + 1)
y_coords = np.linspace(yorig, yorig + cell_size * num_cells_y, num_cells_y + 1)

# Create vertices for all grid cells using NumPy
x1, y1 = np.meshgrid(x_coords[:-1], y_coords[:-1])
x2, y2 = np.meshgrid(x_coords[1:], y_coords[:-1])
x3, y3 = np.meshgrid(x_coords[1:], y_coords[1:])
x4, y4 = np.meshgrid(x_coords[:-1], y_coords[1:])

# Reshape to 1D arrays
x1, x2, x3, x4 = x1.ravel(), x2.ravel(), x3.ravel(), x4.ravel()
y1, y2, y3, y4 = y1.ravel(), y2.ravel(), y3.ravel(), y4.ravel()

# Calculate row and column indices for each cell
rows, cols = np.divmod(np.arange(len(x1)), num_cells_x)

# Create GeoDataFrame with polygons
polygons = [Polygon([(x1[i], y1[i]), (x2[i], y2[i]), (x3[i], y3[i]), (x4[i], y4[i])]) for i in range(len(x1))]
pmgdf = gpd.GeoDataFrame({'row': rows, 'col': cols, 'geometry': polygons}, crs=proj_params)
pmgdf['centroid'] = pmgdf.geometry.centroid

#### Add CBSA information to pmgdf
# Read the CBSA shapefile
cbsa = gpd.read_file('../WRF_analyses/cbsa/tl_2019_us_cbsa.shp', engine="pyogrio")

# Convert the GeoDataFrame to the target CRS
cbsa = cbsa.to_crs("+proj=lcc +lat_1=33 +lat_2=45 +lon_0=-97 +lat_0=40")
cbsa['CBSA'] = cbsa['NAME']
# Create a new GeoDataFrame with centroids
pmgdf_centroids = gpd.GeoDataFrame(geometry=pmgdf['centroid'], crs=pmgdf.crs)

# Perform spatial join based on centroids within cbsa geometry
merged_gdf = gpd.sjoin(pmgdf_centroids, cbsa, predicate='within')

# add to pm geodataframe
pmgdf['CBSA'] = merged_gdf['NAME']
pmgdf['CBSAFP'] =  merged_gdf['CBSAFP']


# Read the .txt file into a pandas DataFrame
population_df = pd.read_csv("../SMOKE_sensitivity_analyses/population.txt", delimiter='\t', header=None, skiprows=25)

# # Specify coordinates to align population and emission data
population_df = population_df.rename(columns = {2:"COLS", 3:"ROWS"})
population_df["COLS"] -= 111 
population_df["ROWS"] -= 126   


pmgdf['PM25_total_tons_2020'] = rwc_2020_new_surg['PM25_total_tons'][0,0,:,:].to_numpy().flatten()
pmgdf['PM25_total_tons_2016'] = rwc_2016['PM25_total_tons'][0,0,:,:].to_numpy().flatten()

PWC_df_emissions = gpd.GeoDataFrame.merge(pmgdf, population_df, left_on=['row', 'col'], right_on=['ROWS', 'COLS'])

PWC_df_emissions['population'] = PWC_df_emissions[6]
# ------------------------------------------------------------------------------------------------------------------------------------

# Plot CONUS emissions and compare for January 2020 and 2016 emissions

# ------------------------------------------------------------------------------------------------------------------------------------


import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np

def plot_emissions(df, title, col="PM25", cmap="viridis", vs=False, counties=False, difference=False, state_color="white", ax=None, title_size=16):
	from shapely.geometry import box

	# Define the target projection
	target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))

	# Generate map features
	resol = '50m'
	ocean = cfeature.NaturalEarthFeature('physical', 'ocean', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])
	lakes = cfeature.NaturalEarthFeature('physical', 'lakes', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])

	# Customize plot appearance
	ax.spines['top'].set_visible(False)
	ax.spines['right'].set_visible(False)
	ax.spines['bottom'].set_visible(False)
	ax.spines['left'].set_visible(False)
	ax.set_xticks([])
	ax.set_yticks([])

	# # Add features to the map
	ax.add_feature(ocean, linewidth=0, zorder=0, facecolor="white")
	ax.add_feature(lakes, linewidth=0, zorder=0, facecolor="white")

	# Set visualization limits
	vmin = vs[0]
	vmax = vs[1]

	# Plot clipped data
	sc = df.plot(ax=ax, column=col, cmap=cmap, legend=False, vmin=vmin, vmax=vmax, zorder=-1, edgecolor="none", antialiased=False)

	# Create the ScalarMappable for the color bar
	norm = Normalize(vmin=vmin, vmax=vmax)
	sm = ScalarMappable(cmap=cmap, norm=norm)
	sm.set_array([])  # Required for colorbar

	# Add the title with adjusted position
	ax.set_title(title, fontsize=title_size, loc='center', pad=10)

	# Adjust layout to ensure that titles fit
	# print('done')
	ax.axis("off")
	return sc, sm

target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))

fig, ax = plt.subplots(1, 1, figsize=(16, 14), subplot_kw={'projection': target_proj})

upper_bound = PWC_df_emissions['PM25_total_tons_2020'].quantile(0.99)

sc, sm = plot_emissions(
	df=PWC_df_emissions,
	col="PM25_total_tons_2020",
	title=f'CONUS January PM₂.₅ Emissions (2020)',
	cmap="cividis_r",
	vs=[0, upper_bound],
	counties=False,
	difference=False,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("Janaury Total PM₂.₅ Emissions (metric tons)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)




fig, ax = plt.subplots(1, 1, figsize=(16, 14), subplot_kw={'projection': target_proj})

upper_bound = PWC_df_emissions['PM25_total_tons_2016'].quantile(0.99)

sc, sm = plot_emissions(
	df=PWC_df_emissions,
	col="PM25_total_tons_2016",
	title=f'CONUS January PM₂.₅ Emissions (2014)',
	cmap="cividis_r",
	vs=[0, upper_bound],
	counties=False,
	difference=False,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("Janaury Total PM₂.₅ Emissions (metric tons)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)




PWC_df_emissions['PM25_diff'] = PWC_df_emissions['PM25_total_tons_2020'] - PWC_df_emissions['PM25_total_tons_2016']
fig, ax = plt.subplots(1, 1, figsize=(16, 14), subplot_kw={'projection': target_proj})
upper_bound = max(abs(PWC_df_emissions['PM25_diff'].quantile(0.01)), abs(PWC_df_emissions['PM25_diff'].quantile(0.99)))
sc, sm = plot_emissions(
	df=PWC_df_emissions,
	col="PM25_diff",
	title=f'Difference in RWC PM₂.₅ Emissions (2020 - 2014)',
	cmap="coolwarm",
	vs=[-upper_bound, upper_bound],
	counties=False,
	difference=True,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("Difference (metric tons)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)


# ------------------------------------------------------------------------------------------------------------------------------------

# table of emissions by species of pm2.5 for each

# ------------------------------------------------------------------------------------------------------------------------------------

# 2020 to 2014 comparison by species: getting total emissions for January 2020 and 2014
jan_total_2020 = 0
jan_total_2014 = 0

components = ['PAL', 'PCA', 'PEC', 'PFE', 'PH2O', 'PK', 'PMG', 'PMN', 'PMOTHR', 'PNCOM', 'PNH4', 'PNO3', 'POC', 'PSI', 'PSO4', 'PTI']

for pm_component in components:
	try:
		jan_total_2020 += float(rwc_2020_new_surg[pm_component].sum() * gps_to_tons)
		jan_total_2014 += float(rwc_2016[pm_component].sum() *  gps_to_tons)

	except Exception as e:
		print(e)


# Species-wise comparison
comparison_dict = {}
for pm_component in components:
    try:
        species_2020 = float(rwc_2020_new_surg[pm_component].sum() * gps_to_tons)
        species_2014 = float(rwc_2016[pm_component].sum() * gps_to_tons)

        comparison_dict[pm_component] = {
            '2020 (tons)': round(species_2020),
            '2014 (tons)': round(species_2014),
            'Percent of Jan 2020 Total': round(100 * species_2020 / jan_total_2020, 1),
            'Percent of Jan 2014 Total': round(100 * species_2014 / jan_total_2014, 1)
        }
    except Exception as e:
        print(f"Error processing {pm_component}: {e}")

print("\n📊 January PM Emissions Comparison (2020 vs 2014)\n")
pd.DataFrame(comparison_dict).T.round(0).astype(int)


# ------------------------------------------------------------------------------------------------------------------------------------

# Plot CBSA emissions plots for 2020

# ------------------------------------------------------------------------------------------------------------------------------------

cbsa_list = [
    "New York-Newark-Jersey City, NY-NJ-PA",
    "Los Angeles-Long Beach-Anaheim, CA",
    "Chicago-Naperville-Elgin, IL-IN-WI",
    "Dallas-Fort Worth-Arlington, TX",
    "Houston-The Woodlands-Sugar Land, TX",
    "Washington-Arlington-Alexandria, DC-VA-MD-WV",
    "Miami-Fort Lauderdale-Pompano Beach, FL",
    "Philadelphia-Camden-Wilmington, PA-NJ-DE-MD",
    "Atlanta-Sandy Springs-Alpharetta, GA",
    "Boston-Cambridge-Newton, MA-NH",
    "Phoenix-Mesa-Chandler, AZ",
    "San Francisco-Oakland-Berkeley, CA",
    "Riverside-San Bernardino-Ontario, CA",
    "Detroit-Warren-Dearborn, MI",
    "Seattle-Tacoma-Bellevue, WA",
    "Minneapolis-St. Paul-Bloomington, MN-WI",
    "San Diego-Chula Vista-Carlsbad, CA",
    "Tampa-St. Petersburg-Clearwater, FL",
    "Denver-Aurora-Lakewood, CO",
    "St. Louis, MO-IL"
]


def plot_MSA(df, cbsa, MSA, title, col="PM25", cmap="viridis", vs=False, counties=False, difference=False, state_color="white", ax=None, title_size = 20):
    from shapely.geometry import box
    
    # Define the target projection
    target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))
    
    # Generate map features
    resol = '50m'
    bodr = cfeature.NaturalEarthFeature(category='cultural', edgecolor='white', name='admin_0_boundary_lines_land', scale='50m', facecolor='none', alpha=0.7)
    ocean = cfeature.NaturalEarthFeature('physical', 'ocean', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])
    lakes = cfeature.NaturalEarthFeature('physical', 'lakes', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])
    states_provinces = cfeature.NaturalEarthFeature(category='cultural', name='admin_1_states_provinces_lines', scale='50m', edgecolor=state_color, facecolor='none')
    
    # Customize plot appearance
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    
    # Add features to the map
    # if counties:
    #     ax.add_feature(COUNTIES, facecolor='none', edgecolor=state_color)
    ax.add_feature(ocean, linewidth=0, zorder=0, facecolor = "white")
    ax.add_feature(lakes, linewidth=0, zorder=0, facecolor = "white")
    # ax.add_feature(states_provinces, edgecolor=state_color, linewidth=0.5, zorder=0)
    
    # Get the geometry for the specified MSA
    msa_geometry = cbsa.loc[cbsa["NAME"] == MSA, "geometry"].iloc[0]
    
    # Clip the data to the CBSA boundary
    clipped_df = df.clip(mask=msa_geometry)
    #clipped_df = gpd.overlay(df, gpd.GeoDataFrame(geometry=[msa_geometry], crs=cbsa.crs), how='intersection')

    # Set visualization limits
    if vs:
        vmin = vs[0]
        vmax = vs[1]
    elif not difference:
        vmin = np.quantile(clipped_df[col], 0.025)
        vmax = np.quantile(clipped_df[col], 0.975)
    else:
        vmin = -max(abs(np.quantile(clipped_df[col], 0.025)), abs(np.quantile(clipped_df[col], 0.975)))
        vmin = max(vmin, -20)
        vmax = -vmin
    
    # Plot clipped data
    legend_bool = True
    sc = clipped_df.plot(ax=ax, column=col, cmap=cmap, legend=False, vmin=vmin, vmax=vmax, zorder=-1, edgecolor="none", antialiased=False)

    # Create the ScalarMappable for the color bar
    norm = Normalize(vmin=vmin, vmax=vmax)
    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])  # Required for colorbar
    
    
    # Add the CBSA boundary
    ax.add_geometries([msa_geometry], crs=target_proj, edgecolor=state_color, facecolor='none', linewidth=1.5)
    
    # Add title
    ax.set_title(title, fontsize = title_size)
    ax.axis("off")
    return sc, sm



# Plot CBSA emissions - concentrations - mortality plots
for MSA in cbsa_list[:]:
	df = PWC_df_emissions.copy()

	emissions_upper_bound = 1
	if df.loc[df['CBSA'] == MSA]['PM25_total_tons_2020'].quantile(0.98) >= 1:
		emissions_upper_bound = max(np.ceil(df.loc[df['CBSA'] == MSA]['PM25_total_tons_2020'].quantile(0.98)), np.ceil(df.loc[df['CBSA'] == MSA]['PM25_total_tons_2016'].quantile(0.98)))

	# Create a Matplotlib figure with 1 row and 3 columns
	target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))
	fig, axes = plt.subplots(nrows=1, ncols=3, figsize=(28, 28), subplot_kw={'projection': target_proj})

	place = MSA.split('-')[0]

	sc, sm = plot_MSA(
			df=df,
			col="PM25_total_tons_2020",
			cbsa = cbsa,
			MSA=MSA,
			title=f'A {place} Emissions (2020)',
			cmap="viridis_r",
			vs=[0, emissions_upper_bound],
			counties=False,
			difference=False,
			ax=axes[0],
			title_size = 24
		)
	colorbar_title_size = 22
	colorbar_tick_size = 22

	cbar = fig.colorbar(sm, ax=axes[0], orientation="vertical", shrink=0.25)
	cbar.ax.tick_params(labelsize=18)
	cbar.ax.set_ylabel("PM₂.₅ Tons Emitted", rotation=90, fontsize=22, labelpad = 7)


	sc, sm = plot_MSA(
			df=df,
			col="PM25_total_tons_2016",
			cbsa = cbsa,
			MSA=MSA,
			title=f'B {place} Emissions (2014)',
			cmap="viridis_r",
			vs=[0, emissions_upper_bound],
			counties=False,
			difference=False,
			ax=axes[1],
			title_size = 24
		)
	colorbar_title_size = 22
	colorbar_tick_size = 22

	cbar = fig.colorbar(sm, ax=axes[1], orientation="vertical", shrink=0.25)
	cbar.ax.tick_params(labelsize=18)
	cbar.ax.set_ylabel("PM₂.₅ Tons Emitted", rotation=90, fontsize=22, labelpad = 7)

	diff_bounds = max(abs(PWC_df_emissions['PM25_diff'].quantile(0.005)), abs(PWC_df_emissions['PM25_diff'].quantile(0.995)))


	sc, sm = plot_MSA(
			df=df,
			col="PM25_diff",
			cbsa = cbsa,
			MSA=MSA,
			title=f'C Difference 2020 - 2014',
			cmap="coolwarm",
			vs=[-diff_bounds, diff_bounds],
			counties=False,
			difference=False,
			ax=axes[2],
			title_size = 24
		)
	colorbar_title_size = 22
	colorbar_tick_size = 22

	cbar = fig.colorbar(sm, ax=axes[2], orientation="vertical", shrink=0.25)
	cbar.ax.tick_params(labelsize=18)
	cbar.ax.set_ylabel("PM₂.₅ Tons Emitted", rotation=90, fontsize=22, labelpad = 7)

    # sc, sm = plot_MSA(
    #         df=df,
    #         col="PM25_RWC_2020",
    #         cbsa = cbsa,
    #         MSA=MSA,
    #         title=f'B {place} RWC Concentrations',
    #         cmap="magma_r",
    #         vs=[0, upper_bound],
    #         counties=False,
    #         difference=False,
    #         ax=axes[1],
    #         title_size = 24
    #     )
    # cbar = fig.colorbar(sm, ax=axes[1], orientation="vertical", shrink=0.25)
    # cbar.ax.tick_params(labelsize=22)
    # cbar.ax.set_ylabel("PM₂.₅ Concentration (µg/m³)", rotation=90, fontsize=22, labelpad = 7)   

    # sc, sm = plot_MSA_mortality(
    #     df=pm_mortality_data_df_2020,
    #     col="Attributable_Mortality_Rate_100000",
    #     MSA=MSA,
    #     title=f'C Attributable Mortality Rate',
    #     validation_df=pd.DataFrame(),  # No validation points for difference
    #     cmap="viridis_r",
    #     vs=False,
    #     counties=False,
    #     difference=False,
    #     ax=axes[2],
    #     state_color="black",# Pass the third axis,
    #     title_size = 24
    # )
    
    # colorbar_title_size = 22
    # colorbar_tick_size = 22
    
    # cbar = fig.colorbar(sm, ax=axes[2], orientation="vertical", shrink=0.25)
    # cbar.ax.tick_params(labelsize=22)
    # cbar.ax.set_ylabel("Deaths per 100,000", rotation=90, fontsize=22, labelpad = 7)
    # plt.show()






PWC_df_emissions['PM25_total_tons_per_person_2020'] = PWC_df_emissions['PM25_total_tons_2020']/PWC_df_emissions['population']
PWC_df_emissions['PM25_total_tons_per_person_2016'] = PWC_df_emissions['PM25_total_tons_2016']/PWC_df_emissions['population']

# Prepare an empty list to store results
results = []

# Loop through each CBSA in the list
for MSA in cbsa_list:
	# Filter the DataFrame for the current CBSA
	cbsa_df = PWC_df_emissions.loc[PWC_df_emissions['CBSA'] == MSA]

	# Flatten the emissions and concentrations for this CBSA
	emissions_2020 = cbsa_df['PM25_total_tons_2020'].values.flatten()
	emissions_2016 = cbsa_df['PM25_total_tons_2016'].values.flatten()

		
	# Store the result in a dictionary or list
	results.append({'CBSA': MSA, 
					'Emissions 2020': round(emissions_2020.sum()), 
					'per_area_2020': round(1000 * emissions_2020.sum()/(cbsa.loc[cbsa['NAME'] == MSA].geometry.area.sum() / 1000000),1),
					'per_capita_2020' : round(emissions_2020.sum()/cbsa_df['population'].sum() * 100000,2),
                    'Emissions 2016': round(emissions_2016.sum()), 
					'per_area_2016': round(1000 * emissions_2016.sum()/(cbsa.loc[cbsa['NAME'] == MSA].geometry.area.sum() / 1000000),1),
					'per_capita_2016' : round(emissions_2016.sum()/cbsa_df['population'].sum() * 100000,2),
					})

# Convert results to DataFrame for better analysis
results_df = pd.DataFrame(results)
results_df = results_df.set_index('CBSA')
results_df



import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
PWC_df_emissions['population_density'] = (PWC_df_emissions['population'] / PWC_df_emissions.geometry.area) * 1_000_000 # per km^2  

# Create 9 log-spaced bins from ~1 to 20000, then a final bin for >20000
max_bin = 10000
log_bins = np.geomspace(1, max_bin, 9)
bins = np.append(log_bins, [np.inf])

# Create bin labels
bin_labels = [f"{int(bins[i])}–{int(bins[i+1])}" if bins[i+1] != np.inf else f"{max_bin}+" 
              for i in range(len(bins) - 1)]

# Bin the population density
PWC_df_emissions['pop_density_bin'] = pd.cut(PWC_df_emissions['population_density'], bins=bins, labels=bin_labels, right=False)

# Group and calculate averages
avg_df = PWC_df_emissions.groupby('pop_density_bin')[['PM25_total_tons_2020', 'PM25_total_tons_2016']].mean().reset_index()

# Plot
bar_width = 0.4
x = np.arange(len(avg_df))

plt.figure(figsize=(14, 7))
plt.bar(x - bar_width/2, avg_df['PM25_total_tons_2020'], width=bar_width, label='2020', color='red', alpha=0.7)
plt.bar(x + bar_width/2, avg_df['PM25_total_tons_2016'], width=bar_width, label='2014', color='blue', alpha=0.7)

plt.xticks(x, bin_labels, rotation=45, ha='right', fontsize=16)
plt.yticks(fontsize = 16)
plt.xlabel('Population Density Bin (people/km², log scale)', fontsize=18)
plt.ylabel('Average RWC Emissions (tons)', fontsize=18)
plt.title('Average RWC PM2.5 Emissions by Population Density Bins', fontsize=20)
plt.legend(fontsize=16)
plt.tight_layout()
plt.show()
