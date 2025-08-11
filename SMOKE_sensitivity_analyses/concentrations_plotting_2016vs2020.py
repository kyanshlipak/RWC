#import necessary libraries
import xarray as xr
import cartopy.crs as ccrs
import numpy as np
import pandas as pd
import geopandas as gpd

#counties shapefile
import cartopy.io.shapereader as shpreader
import cartopy.feature as cfeature
reader = shpreader.Reader('../SMOKE_sensitivity_analyses/counties/countyl010g.shp')
counties = list(reader.geometries())
COUNTIES = cfeature.ShapelyFeature(counties, ccrs.PlateCarree())


# ------------------------------------------------------------------------------------------------------------------------------------

# Loading data for anaysis of WRF-CMAQ chemistry for CONUS for January 2016 emissions from 2020 version RWC

# ------------------------------------------------------------------------------------------------------------------------------------


WRF_DIR = '../WRF_analyses/'
baseline = xr.open_dataset(WRF_DIR + "avg_201601.nc")
rwc_2020 = xr.open_dataset(WRF_DIR + "avg_201601_2020_RWC.nc")
no_rwc = xr.open_dataset(WRF_DIR + "no_rwc_avg_201601.nc")

percent_RWC = 100*(baseline['PM25_TOT'][0,0,:,:] - no_rwc['PM25_TOT'][0,0,:,:])/baseline['PM25_TOT'][0,0,:,:]
percent_RWC_2020 = 100*(rwc_2020['PM25_TOT'][0,0,:,:] - no_rwc['PM25_TOT'][0,0,:,:])/rwc_2020['PM25_TOT'][0,0,:,:]
diff_2020 = rwc_2020['PM25_TOT'][0,0,:,:] - baseline['PM25_TOT'][0,0,:,:]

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

pmgdf['PM25'] = (baseline['PM25_TOT'][0,0,:,:]).to_numpy().flatten()
pmgdf['PM25_2020'] = (rwc_2020['PM25_TOT'][0,0,:,:]).to_numpy().flatten()
pmgdf['PM25_diff'] = (rwc_2020['PM25_TOT'][0,0,:,:] - baseline['PM25_TOT'][0,0,:,:]).to_numpy().flatten()

pmgdf['PM25_RWC'] = (baseline['PM25_TOT'][0,0,:,:] - no_rwc['PM25_TOT'][0,0,:,:]).to_numpy().flatten()
pmgdf['PM25_RWC_2020'] = (rwc_2020['PM25_TOT'][0,0,:,:] - no_rwc['PM25_TOT'][0,0,:,:]).to_numpy().flatten()
pmgdf['PM25_RWC_percent'] =(100* (baseline['PM25_TOT'][0,0,:,:] - no_rwc['PM25_TOT'][0,0,:,:])/baseline['PM25_TOT'][0,0,:,:]).to_numpy().flatten()
pmgdf['PM25_RWC_percent_2020'] = (percent_RWC_2020).to_numpy().flatten()

pmgdf['RWC_percent_diff'] = (pmgdf['PM25_RWC_2020'] - pmgdf['PM25_RWC'])/ pmgdf['PM25'] * 100 

pmgdf['centroid'] = pmgdf.geometry.centroid

# MSA data
cbsa = gpd.read_file(WRF_DIR + 'cbsa/tl_2019_us_cbsa.shp', engine="pyogrio")

# Convert the GeoDataFrame to the target CRS
cbsa = cbsa.to_crs("+proj=lcc +lat_1=33 +lat_2=45 +lon_0=-97 +lat_0=40")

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

PWC_df = gpd.GeoDataFrame.merge(pmgdf, population_df, left_on=['row', 'col'], right_on=['ROWS', 'COLS'])

PWC_df['population'] = PWC_df[6]

PWC_df['PWC_TOT'] = PWC_df['PM25'] * PWC_df['population']
PWC_df['PWC_RWC'] = PWC_df['PM25_RWC'] * PWC_df['population']
PWC_df['PWC_TOT_2020'] = PWC_df['PM25_2020'] * PWC_df['population']
PWC_df['PWC_RWC_2020'] = PWC_df['PM25_RWC_2020'] * PWC_df['population']


total_PWC = PWC_df['PWC_TOT'].sum()
RWC_PWC = PWC_df['PWC_RWC'].sum()

total_PWC_2020 = PWC_df['PWC_TOT_2020'].sum()
RWC_PWC_2020 = PWC_df['PWC_RWC_2020'].sum()


# ------------------------------------------------------------------------------------------------------------------------------------

# Calculate PM2.5 concentrations for the most populous CBSAs and CONUS in table form

# ------------------------------------------------------------------------------------------------------------------------------------


import pandas as pd

# most populous 20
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
    "St. Louis, MO-IL",
    "CONUS"
]

# Iterate through each CBSA in the list
data = []

for cbsa_name in cbsa_list + ["CONUS"]:
	cbsa_df = PWC_df[PWC_df['CBSA'] == cbsa_name] if cbsa_name != "CONUS" else PWC_df

	# Handle division safely
	pop_sum = cbsa_df['population'].sum()
	pwc_tot_2014 = cbsa_df['PWC_TOT'].sum()
	pwc_tot_2020 = cbsa_df['PWC_TOT_2020'].sum()
	pwc_rwc_2014 = cbsa_df['PWC_RWC'].sum()
	pwc_rwc_2020 = cbsa_df['PWC_RWC_2020'].sum()

	# Calculate basic stats
	pm25_rwc_2020_mean = cbsa_df['PM25_RWC_2020'].mean()
	pm25_rwc_2020_max = cbsa_df['PM25_RWC_2020'].max()
	pm25_rwc_2020_iqr = cbsa_df['PM25_RWC_2020'].quantile(0.75) - cbsa_df['PM25_RWC_2020'].quantile(0.25)

	pm25_rwc_2014_max = cbsa_df['PM25_RWC'].max()
	pm25_rwc_2014_iqr = cbsa_df['PM25_RWC'].quantile(0.75) - cbsa_df['PM25_RWC'].quantile(0.25)

	# Means
	pm_2014 = cbsa_df['PM25'].mean()
	pm_2020 = cbsa_df['PM25_2020'].mean()
	pm_2014_rwc = cbsa_df['PM25_RWC'].mean()
	pm_2020_rwc = cbsa_df['PM25_RWC_2020'].mean()

	# Percent of total from RWC
	percent_2014_rwc = pm_2014_rwc / pm_2014 * 100 if pm_2014 else None
	percent_2020_rwc = pm_2020_rwc / pm_2020 * 100 if pm_2020 else None

	# Population-weighted values
	pw_pm25_2014_rwc = pwc_rwc_2014 / pop_sum if pop_sum else None
	pw_pm25_2020_rwc = pwc_rwc_2020 / pop_sum if pop_sum else None
	pw_percent_2014_rwc = (pwc_rwc_2014 / pwc_tot_2014 * 100) if pwc_tot_2014 else None
	pw_percent_2020_rwc = (pwc_rwc_2020 / pwc_tot_2020 * 100) if pwc_tot_2020 else None

	data.append({
		"CBSA": cbsa_name,
		
		# Raw average RWC PM2.5 with percent contribution
		"2014 RWC PM2.5": f"{pm_2014_rwc:.2f} ({percent_2014_rwc:.0f}%)" if pm_2014 and pm_2014_rwc is not None else None,
		"2020 RWC PM2.5": f"{pm_2020_rwc:.2f} ({percent_2020_rwc:.0f}%)" if pm_2020 and pm_2020_rwc is not None else None,

		# Population-weighted version
		"2014 Pop-weighted": f"{pw_pm25_2014_rwc:.2f} ({pw_percent_2014_rwc:.0f}%)" if pw_pm25_2014_rwc is not None and pw_percent_2014_rwc is not None else None,
		"2020 Pop-weighted": f"{pw_pm25_2020_rwc:.2f} ({pw_percent_2020_rwc:.0f}%)" if pw_pm25_2020_rwc is not None and pw_percent_2020_rwc is not None else None,

		# Optional raw metrics for reference
		"Max 2014 RWC": round(pm25_rwc_2014_max, 2),
		"Max 2020 RWC": round(pm25_rwc_2020_max, 2),
		"IQR 2014 RWC": round(pm25_rwc_2014_iqr, 2),
		"IQR 2020 RWC": round(pm25_rwc_2020_iqr, 2),
	})
# Create DataFrame
concentrations_table = pd.DataFrame(data)

# Display the resulting DataFrame
#result_df.to_csv('MSA_20_RWC_results.csv')

print(concentrations_table.round(2))


# ------------------------------------------------------------------------------------------------------------------------------------

#### Urban vs. Rural

# ------------------------------------------------------------------------------------------------------------------------------------
PWC_df['population_density'] = (PWC_df['population'] / PWC_df.geometry.area) * 1_000_000 # per km  


urban = PWC_df.loc[PWC_df['population_density'] >= 1000]
rural = PWC_df.loc[PWC_df['population_density'] < 1000]

print("RWC percent urban", urban['PM25_RWC_2020'].sum() / urban['PM25_2020'].sum() * 100)
print("RWC percent rural",rural['PM25_RWC_2020'].sum() / rural['PM25_2020'].sum() * 100)

print("RWC mean urban", urban['PM25_RWC_2020'].mean())
print("RWC mean rural",rural['PM25_RWC_2020'].mean())


print("RWC percent urban 2014", urban['PM25_RWC'].sum() / urban['PM25'].sum() * 100)
print("RWC percent rural 2014",rural['PM25_RWC'].sum() / rural['PM25'].sum() * 100)

print("RWC mean urban 2014", urban['PM25_RWC'].mean())
print("RWC mean rural 2014",rural['PM25_RWC'].mean())


# ------------------------------------------------------------------------------------------------------------------------------------

#### CONUS Plotting

# ------------------------------------------------------------------------------------------------------------------------------------



import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np

def plot_concentrations(df, title, col="PM25", cmap="viridis", vs=False, counties=False, difference=False, state_color="white", ax=None, title_size=16):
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

upper_bound = PWC_df['PM25_RWC_2020'].quantile(0.997)

sc, sm = plot_concentrations(
	df=PWC_df,
	col="PM25_RWC_2020",
	title=f'CONUS January RWC PM₂.₅ Concentrations (2020)',
	cmap="magma_r",
	vs=[0, upper_bound],
	counties=False,
	difference=False,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("RWC PM₂.₅ Concentrations (µg/m³)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)


fig, ax = plt.subplots(1, 1, figsize=(16, 14), subplot_kw={'projection': target_proj})

#upper_bound = PWC_df['PM25_RWC'].quantile(0.997)

sc, sm = plot_concentrations(
	df=PWC_df,
	col="PM25_RWC",
	title=f'CONUS January RWC PM₂.₅ Concentrations (2014)',
	cmap="magma_r",
	vs=[0, upper_bound],
	counties=False,
	difference=False,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("RWC PM₂.₅ Concentrations (µg/m³)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)


PWC_df['PM25_diff'] = PWC_df['PM25_RWC_2020'] - PWC_df['PM25_RWC']
fig, ax = plt.subplots(1, 1, figsize=(16, 14), subplot_kw={'projection': target_proj})
upper_bound = max(abs(PWC_df['PM25_diff'].quantile(0.003)), abs(PWC_df['PM25_diff'].quantile(0.997)))
sc, sm = plot_concentrations(
	df=PWC_df,
	col="PM25_diff",
	title=f'Difference January RWC PM₂.₅ Concentrations (2020 - 2014)',
	cmap="coolwarm",
	vs=[-upper_bound, upper_bound],
	counties=False,
	difference=True,
	ax=ax,
	title_size=24
)

 # Adjust colorbar
cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7)
cbar.ax.set_ylabel("Difference (µg/m³)", rotation=90, fontsize=20,  labelpad=9)
cbar.ax.tick_params(labelsize=20)


# ------------------------------------------------------------------------------------------------------------------------------------

#### vs. population density

# ------------------------------------------------------------------------------------------------------------------------------------

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Avoid zero or very small values for log binning
min_density = max(PWC_df['population_density'].min(), 1)
max_density = PWC_df['population_density'].max()

# Create 9 log-spaced bins from ~1 to 20000, then a final bin for >20000
max_bin = 10000
log_bins = np.geomspace(min_density, max_bin, 9)
bins = np.append(log_bins, [np.inf])

# Create bin labels
bin_labels = [f"{int(bins[i])}–{int(bins[i+1])}" if bins[i+1] != np.inf else f"{max_bin}+" 
              for i in range(len(bins) - 1)]

# Bin the population density
PWC_df['pop_density_bin'] = pd.cut(PWC_df['population_density'], bins=bins, labels=bin_labels, right=False)

# Group and calculate averages
avg_df = PWC_df.groupby('pop_density_bin')[['PM25_RWC_2020', 'PM25_RWC']].mean().reset_index()

# Plot
bar_width = 0.4
x = np.arange(len(avg_df))

plt.figure(figsize=(14, 7))
plt.bar(x - bar_width/2, avg_df['PM25_RWC_2020'], width=bar_width, label='2020', color='red', alpha=0.7)
plt.bar(x + bar_width/2, avg_df['PM25_RWC'], width=bar_width, label='2014', color='blue', alpha=0.7)

plt.xticks(x, bin_labels, rotation=45, ha='right', fontsize=16)
plt.yticks(fontsize = 16)
plt.xlabel('Population Density Bin (people/km², log scale)', fontsize=18)
plt.ylabel('Average RWC PM2.5 Concentration (µg/m³)', fontsize=18)
plt.title('Average RWC PM2.5Concentration by Population Density Bins', fontsize=20)
plt.legend(fontsize=16)
plt.tight_layout()
plt.show()


# Count number of rows per bin
count_df = PWC_df['pop_density_bin'].value_counts().sort_index().reset_index()
count_df.columns = ['pop_density_bin', 'cell_count']

# Plot
plt.figure(figsize=(14, 6))
plt.bar(count_df['pop_density_bin'], count_df['cell_count'], color='gray', alpha=0.8)

plt.xticks(rotation=45, ha='right', fontsize=18)
plt.yticks(fontsize=18)
plt.xlabel('Population Density Bin (people/km²)', fontsize=18)
plt.ylabel('Number of Cells', fontsize=18)
plt.title('Number of Cells per Population Density Bin', fontsize=20)
plt.tight_layout()
plt.show()


# Group and sum PWC_df by same bins
pop_sum_df = PWC_df.groupby('pop_density_bin')['population'].sum().reset_index()

# Use the same x positions and labels
x = np.arange(len(pop_sum_df))

plt.figure(figsize=(14, 7))
plt.bar(x, pop_sum_df['population']/1e6, color='green', alpha=0.7)

plt.xticks(x, bin_labels, rotation=45, ha='right', fontsize=16)
plt.yticks(fontsize=16)
plt.xlabel('Population Density Bin (people/km², log scale)', fontsize=18)
plt.ylabel('Total Population (in millions)', fontsize=18)
plt.title('Total Population by Population Density Bins', fontsize=20)
plt.tight_layout()
plt.show()




# ------------------------------------------------------------------------------------------------------------------------------------

#### CBSA plotting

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
	df = PWC_df.copy()

	emissions_upper_bound = 3
	if df.loc[df['CBSA'] == MSA]['PM25_RWC_2020'].quantile(0.99) >= 3 or df.loc[df['CBSA'] == MSA]['PM25_RWC'].quantile(0.99) >= 3:
		emissions_upper_bound = max(np.ceil(df.loc[df['CBSA'] == MSA]['PM25_RWC'].quantile(0.99)), np.ceil(df.loc[df['CBSA'] == MSA]['PM25_RWC_2020'].quantile(0.99)))

	# Create a Matplotlib figure with 1 row and 3 columns
	target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))
	fig, axes = plt.subplots(nrows=1, ncols=3, figsize=(28, 28), subplot_kw={'projection': target_proj})

	place = MSA.split('-')[0]

	sc, sm = plot_MSA(
			df=df,
			col="PM25_RWC_2020",
			cbsa = cbsa,
			MSA=MSA,
			title=f'A {place} Concentration (2020)',
			cmap="magma_r",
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
	cbar.ax.set_ylabel("RWC PM₂.₅ Concentration (µg/m³)", rotation=90, fontsize=22, labelpad = 7)


	sc, sm = plot_MSA(
			df=df,
			col="PM25_RWC",
			cbsa = cbsa,
			MSA=MSA,
			title=f'B {place} Concentration (2014)',
			cmap="magma_r",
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
	cbar.ax.set_ylabel("RWC PM₂.₅ Concentration (µg/m³)", rotation=90, fontsize=22, labelpad = 7)

	diff_bounds = max(abs(PWC_df['PM25_diff'].quantile(0.0025)), abs(PWC_df['PM25_diff'].quantile(0.9975)))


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
	cbar.ax.set_ylabel("Difference (µg/m³)", rotation=90, fontsize=22, labelpad = 7)