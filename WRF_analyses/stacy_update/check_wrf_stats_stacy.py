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
	if is_wind_direction:
		removed_percent = 100 * (1 - np.sum(~np.isnan(data)) / len(data))
		print(f"NaNs removed: {removed_percent:.2f}%")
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


def old_stats(data, prediction, is_wind_direction=False):
    x, y = data[~np.isnan(data)], prediction[~np.isnan(data)]  # get rid of NaNs
    mu_d, mu_p = np.mean(x), np.mean(y)
    mb = np.sum(y - x) / len(x)
    ge = np.mean(np.abs(x - y))
    rmse = np.sqrt(np.mean((y - x) ** 2))
    r, p = st.pearsonr(x, y)
    return mu_d, mu_p, mb, ge, rmse, r, p



def validate_meterology_overall(sim, sim_folder, domain='d02', year='2018', month='8', day='31'):
	dir_WRF = r"/home/ksz4578/Heat_Pump_Project/WRF_analyses/WRF_CHECK_STACY/"
	var = ['t2', 'rh', 'winds', 'windir']

	ss = sim_folder * len(var)

	wrf_files = [f"{dir_WRF}{sim_folder[i]}/{v}{domain}.csv" for v in var for i in range(len(sim))]
	station_files = [
		f'{sim_folder[0]}/wrfcheck_withstations_{sim[0]}_T2.csv',
		f'{sim_folder[0]}/wrfcheck_withstations_{sim[0]}_RH.csv',
		f'{sim_folder[0]}/wrfcheck_withstations_{sim[0]}_Wind.csv',
		f'{sim_folder[0]}/wrfcheck_withstations_{sim[0]}_WindDir.csv',
	]

	results = []

	for f in range(len(wrf_files)):
		try:
			stn = pd.read_csv(dir_WRF + station_files[f], index_col=0)
			times = pd.read_csv(dir_WRF + ss[f] + '/completeddata_mini_extras2.csv', index_col=0)

			# use year, month, day
			times_perf = pd.date_range(
				start=f'{year}-{month}-01',
				end=f'{year}-{month}-{day} 23:00:00',
				freq='H'
			)

			stn_domain = stn[stn[f'in_{domain}'] == True].reset_index()
			obs_df = pd.DataFrame([stn_domain[str(i)].tolist() for i in range(len(times))])
			model_df = pd.read_csv(wrf_files[f], index_col=0).T

			times = pd.to_datetime(times['0'])[0:len(times)]
			model_df['dt'] = np.array(times_perf)[0:len(model_df) + 1]
			obs_df['dt'] = times

			obs_df = obs_df.set_index('dt').resample('h').mean()
			model_df = model_df.set_index('dt')

			obs_flat = obs_df.to_numpy().flatten()
			obs_flat = np.where(obs_flat == 2237.0, np.nan, obs_flat)
			
			
			if month == "01" or month == "1":
				model_df = model_df[6:]
			model_flat = model_df.to_numpy().flatten()

			var_name = var[f] + domain
			is_wind_direction = "windir" in var_name

			if 'winds' in var_name:
				obs_flat *= 2.236936
				model_flat *= 2.236936
				winds_obs = obs_df
				winds_model = model_df
			elif is_wind_direction:
				winddir_obs = obs_df
				winddir_model = model_df
			elif 't2' in var_name:
				t2_obs = obs_df
				t2_model = model_df
			elif 'rh' in var_name:
				rh_obs = obs_df
				rh_model = model_df

			mu_d, mu_p, mb, ge, rmse, r, p = stats(obs_flat, model_flat, is_wind_direction=is_wind_direction)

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
		except Exception as e:
			print(f"Error in {var[f]}: {e}")

	return pd.DataFrame(results), winds_obs, winds_model, winddir_obs, winddir_model, t2_obs, t2_model, rh_obs, rh_model


# Convert results to DataFrame for summary
#runname='output_BASE_FINAL_spring_1.33km_sf_rrtmg_5_8_1_v3852'
#runnamed02 = 'output_BASE_spring_4km_sf_rrtmg_10_8_1_v3852'
#runname='output_BASE_FINAL_1.33km_sf_rrtmg_5_8_1_v3852'
#runnamed02='output_BASE_FINAL_4km_sf_rrtmg_10_8_1_v3852'
#runname='output_BASE_FINAL_wint_1.33km_sf_rrtmg_5_8_1_v3852'
#runnamed02='output_BASE_FINAL_wint_4km_sf_rrtmg_10_8_1_v3852'
#runname='output_BASE_FINAL_fall_1.33km_sf_rrtmg_5_8_1_v3852'
#runnamed02='output_BASE_fall_4km_sf_rrtmg_10_8_1_v3852'
# Run metadata
# simsd02 = [
#     'output_BASE_fall_4km_sf_rrtmg_10_8_1_v3852',
#     'output_BASE_FINAL_wint_4km_sf_rrtmg_10_8_1_v3852',
#     'output_BASE_spring_4km_sf_rrtmg_10_8_1_v3852',
#     'output_BASE_FINAL_4km_sf_rrtmg_10_8_1_v3852'
# ]
# sims = [
#     'output_BASE_FINAL_fall_1.33km_sf_rrtmg_5_8_1_v3852',
#     'output_BASE_FINAL_wint_1.33km_sf_rrtmg_5_8_1_v3852',
#     'output_BASE_FINAL_spring_1.33km_sf_rrtmg_5_8_1_v3852',
#     'output_BASE_FINAL_1.33km_sf_rrtmg_5_8_1_v3852'
# ]

# years = ['2018', '2019', '2019', '2018']  # example: Fall, Winter, Spring, Summer
# months = ['10', '01', '04', '08']     # example: Fall, Winter, Spring, Summer
# days = ['31', '31', '30', '31']


years = ['2018']
months = ['08']
days = ['31']
simsd02 = ['output_BASE_FINAL_4km_sf_rrtmg_10_8_1_v3852']
sims = ['output_BASE_FINAL_1.33km_sf_rrtmg_5_8_1_v3852']

all_d02, all_d03 = [], []

for i in range(len(sims)):
    sim = [sims[i]]
    simd02 = [simsd02[i]]
    year, month, day = years[i], months[i], days[i]

    results_d03, winds_obs_d03, winds_model_d03, winddir_obs_d03, winddir_model_d03, t2_obs_d03, t2_model_d03, rh_obs_d03, rh_model_d03 = validate_meterology_overall(sim, simd02, 'd03', year, month, day)
    results_d02, winds_obs_d02, winds_model_d02, winddir_obs_d02, winddir_model_d02, t2_obs_d02, t2_model_d02, rh_obs_d02, rh_model_d02 = validate_meterology_overall(sim, simd02, 'd02', year, month, day)

    all_d02.append(pd.DataFrame(results_d02))
    all_d03.append(pd.DataFrame(results_d03))


# Combine into nice tables for wind direction
seasons = ['Fall', 'Winter', 'Spring', 'Summer']

list_d02 = []
list_d03 = []

for i in range(len(all_d02)):
    # Filter windir rows for d02 and add metadata
    df_d02 = all_d02[i][all_d02[i]['Variable'].str.contains('windir')].copy()
    df_d02['Month'] = months[i]
    df_d02['Season'] = seasons[i]
    list_d02.append(df_d02)

    # Filter windir rows for d03 and add metadata
    df_d03 = all_d03[i][all_d03[i]['Variable'].str.contains('windir')].copy()
    df_d03['Month'] = months[i]
    df_d03['Season'] = seasons[i]
    list_d03.append(df_d03)

df_windir_d02 = pd.concat(list_d02, ignore_index=True)
df_windir_d03 = pd.concat(list_d03, ignore_index=True)

# Optional: reorder columns
cols_order = ['Month', 'Season', 'Variable', 'Mean Observed', 'Mean Predicted', 'Mean Bias',
              'Gross Error', 'RMSE', 'Pearson r', 'p-value']

df_windir_d02 = df_windir_d02[cols_order]
df_windir_d03 = df_windir_d03[cols_order]


### NOW THE COMBINED STATS:

import pandas as pd
import numpy as np
import scipy.stats as st

variables = ['t2', 'rh', 'winds', 'windir']
all_data_d02 = {v: {'obs': [], 'model': []} for v in variables}
all_data_d03 = {v: {'obs': [], 'model': []} for v in variables}

# --- Loop over all months/seasons to gather data ---
for i in range(len(sims)):
    sim = [sims[i]]
    simd02 = [simsd02[i]]
    year, month, day = years[i], months[i], days[i]

    results_d03, winds_obs_d03, winds_model_d03, winddir_obs_d03, winddir_model_d03, t2_obs_d03, t2_model_d03, rh_obs_d03, rh_model_d03 = validate_meterology_overall(sim, simd02, 'd03', year, month, day)
    results_d02, winds_obs_d02, winds_model_d02, winddir_obs_d02, winddir_model_d02, t2_obs_d02, t2_model_d02, rh_obs_d02, rh_model_d02 = validate_meterology_overall(sim, simd02, 'd02', year, month, day)

    # Append flattened arrays (to_numpy flattens the dataframes)
    all_data_d02['t2']['obs'].append(t2_obs_d02.to_numpy().flatten())
    all_data_d02['t2']['model'].append(t2_model_d02.to_numpy().flatten())
    all_data_d02['rh']['obs'].append(rh_obs_d02.to_numpy().flatten())
    all_data_d02['rh']['model'].append(rh_model_d02.to_numpy().flatten())
    all_data_d02['winds']['obs'].append(winds_obs_d02.to_numpy().flatten())
    all_data_d02['winds']['model'].append(winds_model_d02.to_numpy().flatten())
    all_data_d02['windir']['obs'].append(winddir_obs_d02.to_numpy().flatten())
    all_data_d02['windir']['model'].append(winddir_model_d02.to_numpy().flatten())

    all_data_d03['t2']['obs'].append(t2_obs_d03.to_numpy().flatten())
    all_data_d03['t2']['model'].append(t2_model_d03.to_numpy().flatten())
    all_data_d03['rh']['obs'].append(rh_obs_d03.to_numpy().flatten())
    all_data_d03['rh']['model'].append(rh_model_d03.to_numpy().flatten())
    all_data_d03['winds']['obs'].append(winds_obs_d03.to_numpy().flatten())
    all_data_d03['winds']['model'].append(winds_model_d03.to_numpy().flatten())
    all_data_d03['windir']['obs'].append(winddir_obs_d03.to_numpy().flatten())
    all_data_d03['windir']['model'].append(winddir_model_d03.to_numpy().flatten())

# --- Concatenate across all months for each variable/domain ---
for domain_data in [all_data_d02, all_data_d03]:
    for var in variables:
        domain_data[var]['obs'] = np.concatenate(domain_data[var]['obs'])
        domain_data[var]['model'] = np.concatenate(domain_data[var]['model'])

# --- Helper for identifying wind direction variable ---
def is_wind_dir_var(varname):
    return varname == 'windir'

# --- Compute statistics on combined arrays ---
stats_results = {'d02': {}, 'd03': {}}
for var in variables:
    obs = all_data_d02[var]['obs']
    mod = all_data_d02[var]['model']
    stats_results['d02'][var] =stats(obs, mod, is_wind_direction=is_wind_dir_var(var))

    obs = all_data_d03[var]['obs']
    mod = all_data_d03[var]['model']
    stats_results['d03'][var] = stats(obs, mod, is_wind_direction=is_wind_dir_var(var))

# --- Format results into a DataFrame ---
rows = []
for domain in stats_results:
    for var in stats_results[domain]:
        mu_d, mu_p, mb, ge, rmse, r, p = stats_results[domain][var]
        rows.append({
            'Domain': domain,
            'Variable': var,
            'Mean Observed': mu_d,
            'Mean Predicted': mu_p,
            'Mean Bias': mb,
            'Gross Error': ge,
            'RMSE': rmse,
            'Pearson r': r,
            'p-value': p
        })

df_stats = pd.DataFrame(rows)

print(df_stats)
