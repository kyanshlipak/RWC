# --- Imports ---
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Polygon
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import cartopy.crs as ccrs
import cartopy.feature as cfeature


# --- Constants ---
PROJ_PARAMS = {
    'proj': 'lcc',
    'lat_1': 33,
    'lat_2': 45,
    'lon_0': -97,
    'lat_0': 40
}

CBSAS = [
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


# --- Functions ---
def generate_grid(xorig, yorig, cell_size, nx, ny, proj_params):
    x_coords = np.linspace(xorig, xorig + cell_size * nx, nx + 1)
    y_coords = np.linspace(yorig, yorig + cell_size * ny, ny + 1)

    x1, y1 = np.meshgrid(x_coords[:-1], y_coords[:-1])
    x2, y2 = np.meshgrid(x_coords[1:],  y_coords[:-1])
    x3, y3 = np.meshgrid(x_coords[1:],  y_coords[1:])
    x4, y4 = np.meshgrid(x_coords[:-1], y_coords[1:])

    x1, x2, x3, x4 = x1.ravel(), x2.ravel(), x3.ravel(), x4.ravel()
    y1, y2, y3, y4 = y1.ravel(), y2.ravel(), y3.ravel(), y4.ravel()
    rows, cols = np.divmod(np.arange(len(x1)), nx)

    polygons = [Polygon([(x1[i], y1[i]), (x2[i], y2[i]), (x3[i], y3[i]), (x4[i], y4[i])]) for i in range(len(x1))]
    gdf = gpd.GeoDataFrame({'row': rows, 'col': cols, 'geometry': polygons}, crs=proj_params)
    gdf['centroid'] = gdf.geometry.centroid
    return gdf


def attach_cbsa_info(grid_gdf, cbsa_shapefile_path, proj_str):
    cbsa = gpd.read_file(cbsa_shapefile_path, engine="pyogrio")
    cbsa = cbsa.to_crs(proj_str)
    cbsa['CBSA'] = cbsa['NAME']

    centroids_gdf = gpd.GeoDataFrame(geometry=grid_gdf['centroid'], crs=grid_gdf.crs)
    merged = gpd.sjoin(centroids_gdf, cbsa, predicate='within')

    grid_gdf['CBSA'] = merged['NAME']
    grid_gdf['CBSAFP'] = merged['CBSAFP']
    return grid_gdf


def attach_population(grid_gdf, pop_txt_path):
    pop_df = pd.read_csv(pop_txt_path, delimiter='\t', header=None, skiprows=25)
    pop_df = pop_df.rename(columns={2: "COLS", 3: "ROWS"})
    pop_df["COLS"] -= 111
    pop_df["ROWS"] -= 126
    merged = gpd.GeoDataFrame.merge(grid_gdf, pop_df, left_on=['row', 'col'], right_on=['ROWS', 'COLS'])
    merged['population'] = merged[6]
    return merged

def attach_homes(full_df, dirr = r""):
    # Prepare the detached housing surrogate
	detached_housing_df = pd.read_csv(dirr + 'USA_135_NOFILL.txt', delimiter='\t', header=None, skiprows=16)
	detached_housing_df = detached_housing_df.rename(columns={
		2: "COLS",
		3: "ROWS",
		4: "detached_surrogate",
		6: "detached_homes"
	})


	unit_housing_df = pd.read_csv(dirr + 'USA_136_NOFILL.txt', delimiter='\t', header=None, skiprows=16)

	unit_housing_df = unit_housing_df.rename(columns={
		2: "COLS",
		3: "ROWS",
		4: "unit_housing_surrogate",
		6: "unit_housing"
	})


	# Adjust for grid alignment
	detached_housing_df["COLS"] -= (111 + 54)
	detached_housing_df["ROWS"] -= (126 + 171)

	unit_housing_df["COLS"] -= (111 + 54)
	unit_housing_df["ROWS"] -= (126 + 171)

	# Merge once — correctly
	merged = full_df.merge(
		detached_housing_df[['ROWS', 'COLS', 'detached_surrogate', 'detached_homes']],
		left_on=['row', 'col'],
		right_on=['ROWS', 'COLS'],
		how='left'
	)

	merged = merged.merge(
		unit_housing_df[['ROWS', 'COLS', 'unit_housing_surrogate', 'unit_housing']],
		left_on=['row', 'col'],
		right_on=['ROWS', 'COLS'],
		how='left'
	)
	return merged



def plot_population_panels(df, cbsa_list, nrows=5, ncols=4, column = 'population', cmap = 'plasma_r'):
    proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(36, 40), subplot_kw={'projection': proj})
    axes = axes.flatten()

    for i, msa in enumerate(cbsa_list):
        ax = axes[i]
        place = msa.split('-')[0]
        sub_df = df[df['CBSA'] == msa]
        vmax = sub_df[column].quantile(0.995)

        norm = Normalize(vmin=0, vmax=vmax)
        sm = ScalarMappable(norm=norm, cmap=cmap)
        sub_df.plot(column=column, cmap=cmap, ax=ax, transform=proj, norm=norm, linewidth=0, legend=False)

        ax.set_title(place, fontsize=20)
        ax.set_extent([sub_df.total_bounds[0], sub_df.total_bounds[2],
                       sub_df.total_bounds[1], sub_df.total_bounds[3]], crs=proj)
        ax.axis('off')

        # Add colorbar
        cbar = fig.colorbar(sm, ax=ax, orientation="vertical", shrink=0.7, pad=0.01)
        cbar.ax.tick_params(labelsize=16)
        cbar.ax.set_ylabel(column, fontsize=18, labelpad=10)

    # Remove unused axes
    for j in range(len(cbsa_list), len(axes)):
        fig.delaxes(axes[j])

    plt.subplots_adjust(wspace=0.1, hspace=0.3)
    plt.suptitle(f"{column} by CBSA", fontsize=32, y=0.92)
    plt.show()




# --- Main Execution ---
if __name__ == "__main__":
	x0, y0, dx = -2292000, -1584000, 4000
	nx, ny = 1155, 726
	grid = generate_grid(x0, y0, dx, nx, ny, PROJ_PARAMS)

	grid_with_cbsa = attach_cbsa_info(grid, '../WRF_analyses/cbsa/tl_2019_us_cbsa.shp', "+proj=lcc +lat_1=33 +lat_2=45 +lon_0=-97 +lat_0=40")
	full_df = attach_population(grid_with_cbsa, "../SMOKE_sensitivity_analyses/population.txt")
	merged = attach_homes(full_df, dirr = "../SMOKE_sensitivity_analyses/")

	plot_population_panels(merged, CBSAS[:], column = 'population')
	plot_population_panels(merged, CBSAS[:], column = 'detached_homes')
	plot_population_panels(merged, CBSAS[:], column = 'unit_housing')