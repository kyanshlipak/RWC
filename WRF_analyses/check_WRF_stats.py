"""
Meteorological Model Evaluation Script

This script evaluates the performance of WRF-CMAQ meteorological model outputs against observational data from NCDC LCD.
It calculates various statistical metrics (mean bias, gross error, RMSE, correlation) for different
meteorological variables including temperature, humidity, wind speed, and wind direction.

Key Features:
- Handles wind direction calculations using circular statistics
- Processes netCDF and CSV data files
- Computes standard and angular statistics as appropriate
- Generates comparison results between model predictions and observations

Inputs:
- WRF-CMAQ model output files (netCDF and CSV formats)
- Station observation data in CSV format

Outputs:
- Statistical comparison results in DataFrame format

Dependencies:
- pandas, numpy, scipy, netCDF4, matplotlib

Kyan Shlipak May. 2025
"""

import pandas as pd
import numpy as np
import scipy.stats as st
from netCDF4 import Dataset
import matplotlib.pyplot as plt
####################################################################################################################################
# Functions for model evaluation
import numpy as np
import scipy.stats as st

# Function to compute angular distance for wind direction
def angular_distance(a, b):
    # Calculate the difference
    diff = np.abs(a - b)
    
    # Ensure the difference is within the range [0, 180] (shortest angle between the two)
    return np.minimum(diff, 360 - diff)

# Function to compute circular (angular) Pearson correlation
def circular_correlation(theta1_deg, theta2_deg):
    # Convert degrees to radians
    theta1 = np.deg2rad(theta1_deg)
    theta2 = np.deg2rad(theta2_deg)
    
    # Compute mean directions
    mean1 = np.arctan2(np.mean(np.sin(theta1)), np.mean(np.cos(theta1)))
    mean2 = np.arctan2(np.mean(np.sin(theta2)), np.mean(np.cos(theta2)))
    
    # Compute numerator and denominator
    sin_diff1 = np.sin(theta1 - mean1)
    sin_diff2 = np.sin(theta2 - mean2)
    numerator = np.sum(sin_diff1 * sin_diff2)
    denominator = np.sqrt(np.sum(sin_diff1**2) * np.sum(sin_diff2**2))
    
    return numerator / denominator

# Modified stats function to account for wind direction using angular distance and circular Pearson
def stats(data, prediction, is_wind_direction=False):
	x, y = data[~np.isnan(data)], prediction[~np.isnan(data)]  # get rid of NaNs

	if x.shape[0] < 2 or y.shape[0] < 2:
		return 0, 0, 0, 0, 0, 0, 0

	# Use angular distance for wind direction or normal absolute difference
	if is_wind_direction:
		# For wind direction, use angular distance for MB and circular Pearson for r
		error = angular_distance(x, y)
		r = circular_correlation(x, y)
		# diff = (y - x + 180) % 360 - 180
		# mb = np.mean(diff)  # Mean Bias using angular distance for wind direction
		
		# plt.figure(figsize=(6, 4))
		# bins = np.arange(0, 361, 30)
		# plt.hist(y, bins=bins, alpha=0.5, label='Prediction', edgecolor='k')
		# plt.hist(x, bins=bins, alpha=0.5, label='Observation', edgecolor='k')
		# plt.xticks(bins)
		# plt.xlabel("Wind Direction (degrees)")
		# plt.ylabel("Frequency")
		# plt.title("Wind Direction Histogram")
		# plt.legend()
		# plt.grid(True)
		# plt.tight_layout()
		# plt.show()
	else:
		# For all other variables, use linear difference
		error = np.abs(x - y)
		r, _ = st.pearsonr(x, y)  # Standard Pearson correlation
		  # Mean Bias using angular distance for wind direction
		


	# Calculate each statistic
	mb = np.sum(y - x) / len(x)
	mu_d, mu_p = np.mean(x), np.mean(y)
	ge = np.mean(error)
	rmse = np.sqrt(np.mean((error) ** 2))
	p = None  # p-value for correlation is not defined here for circular correlation, can be added if needed

	return mu_d, mu_p, mb, ge, rmse, r, p


# def stats(data, prediction):
#     x, y = data[~np.isnan(data)], prediction[~np.isnan(data)]  # get rid of NaNs
#     mu_d, mu_p = np.mean(x), np.mean(y)
#     mb = np.sum(y - x) / len(x)
#     ge = np.mean(np.abs(x - y))
#     rmse = np.sqrt(np.mean((y - x) ** 2))
#     r, p = st.pearsonr(x, y)
#     return mu_d, mu_p, mb, ge, rmse, r, p

####################################################################################################################################

# Read netCDF for location information

def validate_meterology_overall(sim):
	d02 = Dataset(f"/projects/b1045/wrf-cmaq/output/CONUS4K/output_CONUS4K_d02_4km_sf_rrtmg_10_10_1_v3852/lat_lon_CONUS4K_d02.nc")
	lat, lon = d02['LAT'][0][0].data, d02['LON'][0][0].data

	# Directory and variables for CMAQ run
	domain = 'd02'
	dir_WRF = r"/home/ksz4578/Heat_Pump_Project/WRF_analyses/CMAQ_LCD/"
	var = ['t2', 'rh', 'winddir', 'winds']
	#var = ['winds']

	years = ['2016'] * 4
	months = ['1'] * 4
	days = ['31'] * 4
	months_start = ['1'] * 4
	years_start = ['2016'] * 4
	ss = sim * 4

	# Format file names
	wrf_files_d02 = [dir_WRF + sim[i] + '/' + v + 'd02.csv' for v in var for i in range(len(sim))]
	print(wrf_files_d02)

	# Station data files for comparison
	station_files = [
		f'{sim[0]}/wrfcheck_withstations_{sim[0]}_012016.csv', 
		f'{sim[0]}/wrfcheck_withstations_{sim[0]}_RH.csv',
		f'{sim[0]}/wrfcheck_withstations_{sim[0]}_WindDir.csv',
		f'{sim[0]}/wrfcheck_withstations_{sim[0]}_Wind.csv',
	]

	# Process data for `d02`
	results = []

	for f in range(len(wrf_files_d02)):
		stn = pd.read_csv(dir_WRF + station_files[f], index_col=0)
		
		times = pd.read_csv(dir_WRF + ss[f] + '/completeddata_mini_extras2.csv', index_col=0)
		times_perf = pd.date_range(start=f'{months[f]}-01-{years[f]}', end=f'{months[f]}-{days[f]} {years[f]} 23:00:00', freq='H')
		
		# Filter and process the station data
		stn_d02 = stn[stn.in_d02 == True].reset_index()
		obs_d02 = pd.DataFrame([stn_d02[str(i)].tolist() for i in range(len(times))])
		d02 = pd.read_csv(wrf_files_d02[f], index_col=0).T

		# Convert units (temperature, wind speed)
		#if f == 0:
			#obs_d02 = (obs_d02 - 32) * 5 / 9 + 273.15  # Convert Fahrenheit to Kelvin
		# if f == 3:
		# 	d02 = 2.236936 * d02  # Convert m/s to mph
		
		# Format time columns and align data
		times = np.array(pd.to_datetime(times['0'])[0:len(times)])
		d02['dt'] = np.array(times_perf)[0:len(d02) + 1]
		obs_d02['dt'] = times
		
		# Resample to hourly averages
		obs_d02 = obs_d02.set_index('dt').resample('h').mean()
		d02 = d02.set_index('dt')

		# Flatten the 2D arrays for element-wise comparison
		obs_flat = obs_d02.to_numpy().flatten()
		obs_flat = np.where(obs_flat == 2237.0, np.nan, obs_flat)  # Replace 2237.0 with NaN
		d02_flat = d02[6:].to_numpy().flatten()
		
		# # Calculate statistics
		#print(max(obs_flat))
		var_name = var[f] + 'd02'
		is_wind_direction = False
		if "winddir" in var_name:
			print(var_name)
			is_wind_direction = True
		if 'winds' in var_name:		
			df = pd.DataFrame({
				'obs': obs_flat,
				'd02': d02_flat
			})

			# # Remove rows where obs is exactly zero
			df_clean = df[df['obs'] <= 500].copy()

			# # Reseparate into NumPy arrays
			obs_clean = df_clean['obs'].to_numpy()
			d02_clean = df_clean['d02'].to_numpy()
			obs_flat = obs_clean
			d02_flat = d02_clean

		mu_d, mu_p, mb, ge, rmse, r, p = stats(obs_flat, d02_flat, is_wind_direction = is_wind_direction)
		
		# Store results
		results.append({
			'Variable': var_name,
			'Mean Observed': mu_d,
			'Mean Predicted': mu_p,
			'Mean Bias': mb,
			'Gross Error': ge,
			'RMSE': rmse,
			'Pearson r': r,
			'p-value': p
		})
	return results, obs_clean, d02_clean

# Convert results to DataFrame for summary
sim_2020 = ['output_CONUS4K_d02_2020_RWC_4km_sf_rrtmg_10_10_1_v3852']
sim = ['output_CONUS4K_d02_4km_sf_rrtmg_10_10_1_v3852']

results_df_2020, wind_flat_2020, wind_d02_2020 = validate_meterology_overall(sim_2020)
results_df_2020 = pd.DataFrame(results_df_2020)

results_df,_,_= validate_meterology_overall(sim)

results_df = pd.DataFrame(results_df)
