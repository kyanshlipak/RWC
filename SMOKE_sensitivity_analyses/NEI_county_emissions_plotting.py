
"""
This script performs data analysis and visualization on Residential Wood Combustion (RWC) 
emission data and PM2.5 concentrations. The analysis includes:
- Loading and processing emission data from different years (2016 and 2020).
- Plotting county-level RWC emissions and PM2.5 concentrations using geospatial data.
- Aggregating emissions data by appliance categories (e.g., woodstoves, hydronic heaters, firelogs, etc.).
- Comparing emissions across different months (January vs. July) for RWC.
- Visualizing the differences in PM2.5 emissions between baseline, RWC, and non-RWC scenarios.
- Converting emissions from grams to tons and handling the data in both pandas DataFrames and xarray datasets.
- Performing statistical analysis and generating output for understanding the contributions of RWC to total PM2.5 emissions.

Libraries Used:
- pandas: Data manipulation and processing.
- geopandas: Geospatial analysis and plotting.
- xarray: Handling multi-dimensional data arrays.
- matplotlib, cartopy: Visualization of geospatial data and plots.
- numpy: Array manipulation and mathematical operations.
- pyproj: Handling coordinate projections.
- shapely: Geometry manipulation for geospatial data.

Data Sources:
- RWC emission data files (2016 and 2020).
- SMOKE processed emissions data for January and July 2016.
- U.S. county shapefile for mapping.
"""


#import necessary libraries
import xarray as xr
from netCDF4 import Dataset, MFDataset, num2date
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Proj
import geopandas as gpd

# ------------------------------------------------------------------
# Plot and anaysis of NEI RWC inputs (county level resolution)
# from the 2020 version released in 2023.


my_dir = '../SMOKE_sensitivity_analyses/'
rwc_2016 = pd.read_csv(my_dir +'2016ff.csv',skiprows=29)
rwc_2020 = pd.read_csv(my_dir +'rwc_2020.csv',skiprows=18)

#dictionary mapping state integer FIPS codes to their 2 letter abbreviations
state_mapping = {
        1: 'AL', 2: 'AK', 4: 'AZ', 5: 'AR', 6: 'CA',
        8: 'CO', 9: 'CT', 10: 'DE', 11:'DC',12: 'FL', 13: 'GA',
        15: 'HI', 16: 'ID', 17: 'IL', 18: 'IN', 19: 'IA',
        20: 'KS', 21: 'KY', 22: 'LA', 23: 'ME', 24: 'MD',
        25: 'MA', 26: 'MI', 27: 'MN', 28: 'MS', 29: 'MO',
        30: 'MT', 31: 'NE', 32: 'NV', 33: 'NH', 34: 'NJ',
        35: 'NM', 36: 'NY', 37: 'NC', 38: 'ND', 39: 'OH',
        40: 'OK', 41: 'OR', 42: 'PA', 44: 'RI', 45: 'SC',
        46: 'SD', 47: 'TN', 48: 'TX', 49: 'UT', 50: 'VT',
        51: 'VA', 53: 'WA', 54: 'WV', 55: 'WI', 56: 'WY'
}

#for a smoke input file, get FIPS codes, state codes
def process_SMOKE_file(rwc):
    #rename column
    rwc = rwc.rename(columns={"poll": "emission"})

    #make sure all FIPS are five digits
    
    rwc.loc[rwc["region_cd"] < 10000, 'region_cd'] = '0' + rwc.loc[rwc["region_cd"] < 10000]['region_cd'].astype(str)

    # Converting the column of five-digit integers to strings and extracting the first two digits
    rwc['state_int'] = rwc['region_cd'].astype(str).str[:2]

    # Converting the extracted first two digits back to integers
    rwc['state_int'] = rwc['state_int'].astype(int)

    # Mapping integers to state abbreviations
    rwc['state'] = rwc['state_int'].map(state_mapping)
    rwc['ann_value'].fillna(0.001, inplace=True)
    rwc = rwc[['country_cd', 'region_cd', 'scc', 'emission', 'ann_value', 'state_int', 'state']]
    return rwc

rwc_2016 = process_SMOKE_file(rwc_2016)
rwc_2020 = process_SMOKE_file(rwc_2020)


import geopandas as gpd
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from shapely.geometry import Polygon

# Load US county shapefile
shapefile_path = my_dir + "counties/tl_2024_us_county.shp"  # Update this path
gdf_counties = gpd.read_file(shapefile_path)
target_proj = ccrs.LambertConformal(central_longitude=-97, central_latitude=40, standard_parallels=(33, 45))




def plot_counties_matplotlib(dataframe, scc=False, emission="PM25-PRI", key="ann_value", comparison=False, endpoints=False, title = f"Annual Total RWC Primary PM₂.₅ Emissions", label = "Primary PM₂.₅ Emissions"):
    # Filter data
    if not scc:
        dataframe = dataframe.loc[dataframe['emission'] == emission].groupby('region_cd')[key].sum().reset_index()
    else:
        dataframe = dataframe.loc[(dataframe["scc"] == scc) & (dataframe["emission"] == emission)]

    dataframe['region_cd'] = dataframe['region_cd'].astype(str)

    # Merge emissions data with county geometries
    merged_gdf = gdf_counties.merge(dataframe, left_on="GEOID", right_on="region_cd", how="left").fillna(0)
    merged_gdf = merged_gdf[merged_gdf.geometry.within(Polygon([[-125, 24], [-66, 24], [-66, 50], [-125, 50]]))]

    print(merged_gdf.shape)
    # Define colormap
    cmap = "coolwarm" if comparison else "viridis"

    # Define color range
    if not endpoints:
        if comparison:
            ninety = max(abs(dataframe[key].quantile(0.025)), abs(dataframe[key].quantile(0.975)))
            endpoints = [-ninety, ninety]
        else:
            endpoints = [0, dataframe[key].quantile(0.9875)]

    # Create figure and axis with projection
    fig, ax = plt.subplots(figsize=(12, 8), subplot_kw={"projection": target_proj})
    resol = '10m'
    lakes = cfeature.NaturalEarthFeature('physical', 'lakes', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])

    # Add basemap features (transform lakes and ocean to match target_proj)
    ax.add_feature(cfeature.OCEAN, facecolor="white", edgecolor="none", zorder = 1)
    ax.add_feature(lakes, facecolor = 'white', linewidth = 0)

    # Transform merged_gdf to target projection CRS before plotting
    merged_gdf = merged_gdf.to_crs(target_proj.proj4_init)

    # Plot county emissions
    im = merged_gdf.plot(column=key, cmap=cmap, linewidth=0, edgecolor="black", legend=False, vmin=endpoints[0], vmax=endpoints[1], ax=ax, zorder=0)

    # Add colorbar
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=endpoints[0], vmax=endpoints[1]))
    cbar = fig.colorbar(sm, ax=ax, fraction=0.03, aspect=20)
    cbar.set_label(label, fontsize=16)
    cbar.ax.tick_params(labelsize=16)  # Increase tick label size

    # Title and display
    ax.set_title(title, fontsize=18)
    ax.set_extent([-120, -74, 23, 50])
    ax.axis("off")

    plt.show()
    return dataframe, gdf_counties, merged_gdf


def plot_counties_comparison(df_2020, df_2014, scc=False, emission="PM25-PRI", key="ann_value", title_prefix="RWC Primary PM₂.₅ Emissions", cmap="viridis_r", diff_cmap="coolwarm"):
    import matplotlib.pyplot as plt
    import cartopy.feature as cfeature
    from shapely.geometry import Polygon
    import matplotlib as mpl

    def prepare_data(df, label):
        # Filter
        if not scc:
            df = df.loc[df['emission'] == emission].groupby('region_cd')[key].sum().reset_index()
        else:
            df = df.loc[(df["scc"] == scc) & (df["emission"] == emission)]
        df['region_cd'] = df['region_cd'].astype(str)
        df = gdf_counties.merge(df, left_on="GEOID", right_on="region_cd", how="left").fillna(0)
        df = df[df.geometry.within(Polygon([[-125, 24], [-66, 24], [-66, 50], [-125, 50]]))]
        df["label"] = label
        return df.to_crs(target_proj.proj4_init)

    # Prepare GeoDataFrames
    gdf_2020 = prepare_data(df_2020, "2020")
    gdf_2014 = prepare_data(df_2014, "2014")

    # Compute difference
    gdf_diff = gdf_2020.copy()
    gdf_diff[key] = gdf_2020[key] - gdf_2014[key]
    gdf_diff["label"] = "Difference"

    # Color scale endpoints
    shared_vmin = 0
    shared_vmax = max(gdf_2020[key].quantile(0.9875), gdf_2014[key].quantile(0.9875))
    diff_max = max(abs(gdf_diff[key].quantile(0.0125)), abs(gdf_diff[key].quantile(0.9875)))

    # Set up figure
    fig, axes = plt.subplots(1, 3, figsize=(21, 8), subplot_kw={'projection': target_proj})
    for ax in axes:
        ax.set_extent([-120, -74, 23, 50])
        resol = '10m'
        lakes = cfeature.NaturalEarthFeature('physical', 'lakes', scale=resol, edgecolor='black', facecolor=cfeature.COLORS['water'])

        # Add basemap features (transform lakes and ocean to match target_proj)
        ax.add_feature(cfeature.OCEAN, facecolor="white", edgecolor="none", zorder = 1)
        ax.add_feature(lakes, facecolor = 'white', linewidth = 0)
        ax.axis("off")

    # Plot panels
    panels = [
        (gdf_2020, axes[0], f"{title_prefix} (2020)", cmap, shared_vmin, shared_vmax),
        (gdf_2014, axes[1], f"{title_prefix} (2014)", cmap, shared_vmin, shared_vmax),
        (gdf_diff,  axes[2], f"Difference (2020 − 2014)", diff_cmap, -diff_max, diff_max)
    ]
    i = 0
    for gdf, ax, title, cmap_used, vmin, vmax in panels:
        gdf.plot(column=key, cmap=cmap_used, linewidth=0, edgecolor="black",
                    legend=False, vmin=vmin, vmax=vmax, ax=ax, zorder=0)
        sm = plt.cm.ScalarMappable(cmap=cmap_used, norm=mpl.colors.Normalize(vmin=vmin, vmax=vmax))
        cbar = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.01)
        if i < 2:
            cbar.set_label("Primary PM₂.₅ Emissions (metric tons)", fontsize=14)
        else:
            cbar.set_label("Difference (metric tons)", fontsize=14)
        cbar.ax.tick_params(labelsize=12)
        ax.set_title(title, fontsize=16)
        i+=1

    plt.tight_layout()
    plt.show()

    return gdf_2020, gdf_2014, gdf_diff


# Merge the two DataFrames on the common keys
merged = rwc_2020.merge(
    rwc_2016,
    on=['region_cd', 'scc', 'emission'],
    suffixes=('_2020', '_2016')
)

# Calculate the difference
merged['ann_value_diff'] = merged['ann_value_2020'] - merged['ann_value_2016']


plot_counties_comparison(rwc_2020, rwc_2016)
plot_counties_matplotlib(merged, scc=False, emission="PM25-PRI", key="ann_value_diff", comparison=True, title="Difference in RWC Primary PM₂.₅ Emissions (2020 - 2014)", label = "Difference (metric tons)")

outdoor_wb = rwc_2020.loc[(rwc_2020['scc'] ==2104008700) & (rwc_2020['emission'] == "PM25-PRI")]['ann_value'].sum()
sum = rwc_2020.loc[(rwc_2020['emission'] == "PM25-PRI")]['ann_value'].sum()
print(f"Percent total emissions from outdoor woodburning {outdoor_wb/sum * 100}")


import geopandas as gpd
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from shapely.geometry import Polygon

# Define appliance categories and their relevant SCC codes
relevant_sccs = {
    2104009000: "Firelog",
    2104008100: "Fireplace: General",
    2104008210: "Woodstove: fireplace inserts; non-EPA certified ",
    2104008220: "Woodstove: fireplace inserts; EPA certified; non-catalytic ",
    2104008230: "Woodstove: fireplace inserts; EPA certified; catalytic",
    2104008310: "Woodstove: freestanding, non-EPA certified ",
    2104008320: "Woodstove: freestanding, EPA certified, non-catalytic",
    2104008330: "Woodstove: freestanding, EPA certified, catalytic",
    2104008400: "Woodstove: pellet-fired, general (freestanding or FP insert) ",
    2104008510: "Furnace: Indoor, cordwood-fired, non-EPA certified",
    2104008610: "Hydronic heater: outdoor",  
    2104008700: "Outdoor wood burning device",
}

woodstoves = [
    2104008210, 2104008220, 2104008230, 2104008300, 2104008310, 
    2104008320, 2104008330, 2104008400
]

hydronics = [2104008610, 2104008630, 2104008620]
furnaces = [2104008510, 2104008530]
firelogs = [2104009000]
fireplaces = [2104008100]
outdoors = [2104008700]

# Function to aggregate the data based on appliance category
def aggregate(df, scc_array):
    return df.loc[df['scc'].isin(scc_array)].groupby(['region_cd', 'emission'])['ann_value'].sum().reset_index()


# Appliance categories
appliance_categories = [
    (woodstoves, "Woodstove"),
    (hydronics, "Hydronic"),
    (furnaces, "Furnace"),
    (firelogs, "Firelog"),
    (fireplaces, "Fireplace"),
    (outdoors, "Outdoor Woodburning")
]

for (appliance_sccs, appliance_string) in appliance_categories[:]:
	agg_data_2020 = aggregate(rwc_2020, appliance_sccs)
	agg_data_2020['region_cd'] = agg_data_2020['region_cd'].astype(str)
	agg_data_2016 = aggregate(rwc_2016, appliance_sccs)
	agg_data_2016['region_cd'] = agg_data_2016['region_cd'].astype(str)
	plot_counties_comparison(agg_data_2020, agg_data_2016, scc=False, title_prefix=f"{appliance_string} PM₂.₅ Emissions", emission="PM25-PRI", key="ann_value")


print("Total pm2.5 primary emissions", rwc_2020.loc[rwc_2020['emission'] == "PM25-PRI"]['ann_value'].sum())


# Aggregate 2020 data
emis_state_2020 = (
    rwc_2020[rwc_2020['emission'] == "PM25-PRI"]
    .groupby('state')['ann_value']
    .sum()
    .astype(int)
    .rename("2020")
)

# Aggregate 2016 data
emis_state_2016 = (
    rwc_2016[rwc_2016['emission'] == "PM25-PRI"]
    .groupby('state')['ann_value']
    .sum()
    .astype(int)
    .rename("2014")
)
 
# Combine into single DataFrame
emis_state = pd.concat([emis_state_2020, emis_state_2016], axis=1).sort_values(by='2020', ascending=False)
