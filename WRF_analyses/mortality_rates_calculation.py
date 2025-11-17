# Description: 
#   This script analyzes the health impacts of PM2.5 pollution from Residential Wood Combustion (RWC).
#   It integrates census tract-level pollution data, demographic information, and mortality rates
#   to estimate attributable mortality using concentration-response functions.
#
# Key Functionalities:
#   1. Processes census tract shapefiles with PM2.5 and demographic data
#   2. Merges with mortality rate data from BenMAP
#   3. Aligns age group categories between population and mortality data
#   4. Calculates baseline mortality rates by census tract
#   5. Estimates attributable mortality using relative risk functions
#   6. Performs sensitivity analysis with different relative risk values
#
# Input Files:
#   - Shapefiles: 
#     * census_tract_data/2020_rwc_census_tract_pm25.shp (PM2.5 and demographic data)
#     * cbsa/tl_2019_us_cbsa.shp (CBSA boundaries)
#   - CSV files:
#     * BenMAP_mortality.csv (Mortality rate data)
#     * nhgis_ages/nhgis0006_ds244_20195_tract.csv (Population age structure)
#
# Outputs:
#   - Geodataframe with calculated attributable mortality estimates
#   - Console output of total attributable mortality estimates for different RR values
#
# Dependencies:
#   - pandas, geopandas


import pandas as pd
import geopandas as gpd


def import_rwc_shapefile(loc = 'census_tract_data/2016_rwc_census_tract_pm25.shp'):
    """"
	Reads shapefile into geopandas dataframe
	minor formatting to merge EJ_index df and rename/change datatypes
	"2016_rwc_census_tract_pm25.shp" is a shapefile including pm2.5, ACS population characteristics,
	and geographic data
	"""
    rwc_census_tract_baseline = gpd.read_file(loc)
    rwc_census_tract_baseline = rwc_census_tract_baseline.rename(columns={
               "White alon":    "White",
               "Black or A":    "Black",
               "American I":    "American Indian",
               "Asian alon":    "Asian",
               "Native Haw":    "Native Hawaiian or Pacific Islander",
               'Some Other': 'Other', 
               'Two or Mor': 'Two or More Races',
               'Hispanic o': 'Hispanic'
                       })
    
    rwc_census_tract_baseline['GEOID_x'] = rwc_census_tract_baseline['GEOID_x'].astype(int)
    #rwc_census_tract_baseline = rwc_census_tract_baseline.merge(EJ_index[['GEOID', 'SPL_EJI']], left_on='GEOID_x', right_on='GEOID', how='left')
    rwc_census_tract_baseline['COUNTYFP'] = rwc_census_tract_baseline['COUNTYFP'].astype(int)
    rwc_census_tract_baseline['STATEFP'] = rwc_census_tract_baseline['STATEFP'].astype(float)
    return rwc_census_tract_baseline

# read the rwc census tract level pollution and population data
rwc_census_tract_2020 = import_rwc_shapefile(loc = '2020_rwc_census_tract_pm25.shp')  # RWC
#rwc_census_tract_2020 = import_rwc_shapefile(loc = '2020_Total_census_tract_pm25.shp')  # total population impact


rwc_census_tract_baseline = import_rwc_shapefile(loc = 'census_tract_data/2016_rwc_census_tract_pm25.shp')

# Combined statistical area shapefile data
cbsa = gpd.read_file('cbsa/tl_2019_us_cbsa.shp', engine="pyogrio")

# Convert the GeoDataFrame to the target CRS
cbsa = cbsa.to_crs(rwc_census_tract_2020.crs)
cbsa['CBSA'] = cbsa['NAME']

def add_CBSA(rwc_census_tract_baseline, cbsa):
    """
    Add the CBSA information to the rwc census tract geodataframe.
    CBSA info was obtained from the IPUMS NIGHS.
    Uses centroids, but in reality, census tract lines align with conuty --> CBSA
    """
    
    # Convert centroid to GeoDataFrame to use in spatial join
    rwc_census_tract_baseline = rwc_census_tract_baseline.copy(deep = True)
    rwc_census_tract_baseline['centroid'] = rwc_census_tract_baseline.geometry.centroid
    centroids_gdf = rwc_census_tract_baseline.set_geometry('centroid')
    
    
    # Perform spatial join based on centroid within cbsa geometry
    rwc_census_tract_baseline_merged = gpd.sjoin(centroids_gdf, cbsa[['geometry', 'CBSA']], predicate='within', how = 'left')
    
    # Merge the CBSA column back to the original rwc_census_tract_baseline dataframe
    rwc_census_tract_baseline['CBSA'] = rwc_census_tract_baseline_merged['CBSA']
    return rwc_census_tract_baseline

# add CBSA data
rwc_census_tract_2020 = add_CBSA(rwc_census_tract_2020, cbsa)
rwc_census_tract_2020['concentrat'] = rwc_census_tract_2020['PM25_TOT']
#rwc_census_tract_baseline = add_CBSA(rwc_census_tract_baseline, cbsa)

#______________________________________________________________________________________

"""
Okay so now we have a gdf with population characteristics, 
census tract shapes, pollution information, and CBSA info.
Next step is to read and clean/process the mortality data
"""

# read our mortality data
mortality_data = pd.read_csv("health_data/BenMAP_mortality.csv")


###
### Now we need to make a GISJOIN column to allow for merges with the big census tract gdf
###
mortality_data['Row'] = mortality_data['Row'].astype(str)
mortality_data['Column'] = mortality_data['Column'].astype(str)

# Step 1: Format 'Row' to be a 5-digit County FIPS code
mortality_data['County_FIPS'] = mortality_data['Row'].astype(str).str.zfill(5)

# Step 2: Format 'Column' to be a 6-digit Tract FIPS code
mortality_data['Tract_FIPS'] = mortality_data['Column'].astype(str).str.zfill(6)

# Step 3: Derive State FIPS Code (first 2 digits of the Tract FIPS code)
mortality_data['State_FIPS'] = mortality_data['County_FIPS'].str[:2]
mortality_data['County_FIPS'] = mortality_data['County_FIPS'].str[2:]

# Step 4: Create GISJOIN by concatenating 'G' + State FIPS + County FIPS + Tract FIPS + Suffix
mortality_data['GISJOIN'] = 'G' + mortality_data['State_FIPS'] + '0' +  mortality_data['County_FIPS'] + '0' + mortality_data['Tract_FIPS']


### Next we  need to deal with the age ranges
# 1: Make age range table
mortality_data["Age Range"] = mortality_data["Start Age"].astype(str) + "-" + mortality_data["End Age"].astype(str)

# 2: Pivot the table
pivoted_df = mortality_data.pivot_table(index=["GISJOIN", "Endpoint"],
                            columns="Age Range", values="Value").reset_index()

# 3: Aggregate age ranges of mortality data to match ACS age information
age_mapping = {
    "0-0": ["0-5"],
    "1-4": ["0-5"],
    "5-14": ["5-9", "10-14"],
    "15-24": ["15-17", "18-19", "20-21", "22-24"],
    "25-34": ["25-29", "30-34"],
    "35-44": ["35-39", "40-44"],
    "45-54": ["45-49", "50-54"],
    "55-64": ["55-59", "60-64"],
    "65-74": ["65-69", "70-74"],
    "75-84": ["75-79", "80-84"],
    "85-99": ["85+"]
}


# sum columns based on the mapping
mapped_df = pd.DataFrame()
mapped_df['GISJOIN'] = pivoted_df['GISJOIN']

for mapped_range, age_ranges in age_mapping.items():
    # Sum the columns corresponding to the age ranges in the mapping
    for col in age_ranges:
        mapped_df[col] = pivoted_df[mapped_range]

# Add non-age columns (GISJOIN, Endpoint) to the new DataFrame
mapped_df['Endpoint'] = pivoted_df['Endpoint']
mortality_data = mapped_df


#______________________________________________________________________________________

"""
Process age data from the ACS to match health dataframe
"""

age_data = pd.read_csv("nhgis_ages/nhgis0006_ds244_20195_tract.csv")

# Define age range groups for summing, with column ranges for males and females
age_ranges = {
    '0-5': ['ALT0E003', 'ALT0E027'],
    '5-9': ['ALT0E004', 'ALT0E028'],
    '10-14': ['ALT0E005', 'ALT0E029'],
    '15-17': ['ALT0E006', 'ALT0E030'],
    '18-19': ['ALT0E007', 'ALT0E031'],
    '20-21': ['ALT0E008', 'ALT0E009', 'ALT0E032', 'ALT0E033'],
    '22-24': ['ALT0E010', 'ALT0E034'],
    '25-29': ['ALT0E011', 'ALT0E035'],
    '30-34': ['ALT0E012', 'ALT0E036'],
    '35-39': ['ALT0E013', 'ALT0E037'],
    '40-44': ['ALT0E014', 'ALT0E038'],
    '45-49': ['ALT0E015', 'ALT0E039'],
    '50-54': ['ALT0E016', 'ALT0E040'],
    '55-59': ['ALT0E017', 'ALT0E041'],
    '60-64': ['ALT0E018', 'ALT0E019', 'ALT0E042', 'ALT0E043'],
    '65-69': ['ALT0E020', 'ALT0E021', 'ALT0E044', 'ALT0E045'],
    '70-74': ['ALT0E022', 'ALT0E046'],
    '75-79': ['ALT0E023', 'ALT0E047'],
    '80-84': ['ALT0E024', 'ALT0E048'],
    '85+': ['ALT0E025', 'ALT0E049']
}

# Calculate total population for each age range
for age_range, columns in age_ranges.items():
    age_data[age_range] = age_data[columns].sum(axis=1)

# Drop the original columns (the ones that go ALTOM0...)
age_data = age_data.drop(columns=[col for cols in age_ranges.values() for col in cols])

# Get rid of other columns we don't need (sorry there might be a better way to do this)
for col in [
    "YEAR", "STUSAB", "REGIONA", "DIVISIONA", "STATE", "STATEA", "COUNTY", 
    "COUNTYA", "COUSUBA", "PLACEA", "TRACTA", "BLKGRPA", "CONCITA", "AIANHHA", 
    "RES_ONLYA", "TRUSTA", "AIHHTLI", "AITSCEA", "ANRCA", "CBSAA", "CSAA", 
    "METDIVA", "NECTAA", "CNECTAA", "NECTADIVA", "UAA", "CDCURRA", "SLDUA", 
    "SLDLA", "ZCTA5A", "SUBMCDA", "SDELMA", "SDSECA", "SDUNIA", "PCI", 
    "PUMAA", "GEOID", "BTTRA", "BTBGA", "NAME_E"]:# "ALT0E001", "ALT0E002", 
    # "ALT0E003", "ALT0E004", "ALT0E005", "ALT0E006", "ALT0E007", "ALT0E008", 
    # "ALT0E009", "ALT0E010", "ALT0E011", "ALT0E012", "ALT0E013", "ALT0E014", 
    # "ALT0E015", "ALT0E016", "ALT0E017", "ALT0E018", "ALT0E019", "ALT0E020", 
    # "ALT0E021", "ALT0E022", "ALT0E023", "ALT0E024", "ALT0E025", "ALT0E026", 
    # "ALT0E027", "ALT0E028", "ALT0E029", "ALT0E030", "ALT0E031", "ALT0E032", 
    # "ALT0E033", "ALT0E034", "ALT0E035", "ALT0E036", "ALT0E037", "ALT0E038", 
    # "ALT0E039", "ALT0E040", "ALT0E041", "ALT0E042", "ALT0E043", "ALT0E044", 
    # "ALT0E045", "ALT0E046", "ALT0E047", "ALT0E048", "ALT0E049", "NAME_M", 
    # "ALT0M001", "ALT0M002", "ALT0M026"

    del age_data[col]


#______________________________________________________________________________________

"""
Merge age and mortality data to calculate baseline all-cause mortality by census tract
"""

merged_data = pd.merge(age_data, mortality_data, on='GISJOIN', suffixes=('_population', '_mortality'))

###
###  Compute mortality * population for each age bin
###
age_bins = ['0-5', '5-9', '10-14', '15-17', '18-19', '20-21', '22-24',
            '25-29', '30-34', '35-39', '40-44', '45-49', '50-54', '55-59',
            '60-64', '65-69', '70-74', '75-79', '80-84']#, '85+']

# Initialize a list to store the results
mortality_rates = []

# Iterate over each GISJOIN census tract
for _, row in merged_data.iterrows():
    total_population = row[[col + '_population' for col in age_bins]].sum()  # Sum of population for all age bins. ig this is ineffiicent but im not changing it now :(
    total_mortality = sum(row[age_bin + '_mortality'] * row[age_bin + '_population'] for age_bin in age_bins)  # Sum of mortality * population for each tract
    overall_mortality_rate = total_mortality / total_population if total_population != 0 else 0  # Avoid division by zero (not sure if there are any zero pop, but leavin it)
    mortality_rates.append(overall_mortality_rate) # 

# Add the calculated mortality rates to the DataFrame
merged_data['overall_mortality_rate'] = mortality_rates


###
###  Compute mortality * population for each age bin > 25
###  for my specific concentration response function
###

# Age bins to consider for age > 25
age_bins_over_25 = ['25-29', '30-34', '35-39', '40-44', '45-49', '50-54', '55-59',
                    '60-64', '65-69', '70-74', '75-79', '80-84']#,'85+']

# Initialize a list to store the results
mortality_rates_over_25 = []
population_over_25 = []

# Iterate over each GISJOIN census tract
for _, row in merged_data.iterrows():
    total_population_over_25 = row[[col + '_population' for col in age_bins_over_25]].sum()  # Sum of population for age bins > 25
    total_mortality_over_25 = sum(row[age_bin + '_mortality'] * row[age_bin + '_population'] for age_bin in age_bins_over_25)  # Sum of mortality * population for age bins > 25
    overall_mortality_rate_over_25 = total_mortality_over_25 / total_population_over_25 if total_population_over_25 != 0 else 0  # Avoid division by zero
    mortality_rates_over_25.append(overall_mortality_rate_over_25)
    population_over_25.append(total_population_over_25)

# Add the calculated mortality rates for age > 25 to the DataFrame
merged_data['overall_mortality_rate_over_25'] = mortality_rates_over_25
merged_data['population_over_25'] = population_over_25

merged_data.to_csv("health_data/merged_baseline_mortality_rate.csv")
#______________________________________________________________________________________

"""
We have "merged_data" with all-cause mortality information by census tract
and we have gdf with population characteristics, 
census tract shapes, pollution information, and CBSA info.
Put it all together!
"""

# merge population & pollution information with mortality information
pm_mortality_data_df_2020 =  pd.merge(rwc_census_tract_2020, merged_data, on = "GISJOIN")

# calculations!
def mortality_function(pm_mortality_data_df, relative_risk = 1.08):
	pm_mortality_data_df = pm_mortality_data_df.copy(deep = True) # full copy so changes don't happen to the inputted df

	# divide by four because only three months of the year
	# 1.08 is per 10µg/m^3 so we divide by 10
	# real realtive risk as opposed to the relative risk function(concentration)
	pm_mortality_data_df['real_relative_risk'] = relative_risk ** (pm_mortality_data_df['concentrat'] / 10 /4) 

	# attributable fraction from relative risk
	pm_mortality_data_df['AF'] = (pm_mortality_data_df['real_relative_risk'] - 1) / pm_mortality_data_df['real_relative_risk']

	# attributable mortality using (tract population) * (tract all cause mortality rate over 25) * (RWC PM attributable fraction)
	pm_mortality_data_df['Attributable_Mortality'] = pm_mortality_data_df['population_over_25'] * pm_mortality_data_df['overall_mortality_rate_over_25'] * pm_mortality_data_df['AF']

	# rate (population not included)
	pm_mortality_data_df['Attributable_Mortality_Rate'] = pm_mortality_data_df['overall_mortality_rate_over_25'] * pm_mortality_data_df['AF']

	# printing total estimated attributable mortalities for domain (CONUS) for the given RR
	print("RR:", relative_risk, " - ", round(pm_mortality_data_df['Attributable_Mortality'].sum()))
	return pm_mortality_data_df, pm_mortality_data_df[['Attributable_Mortality', 'Attributable_Mortality_Rate']]



# Calculate mortalities for RR and 95% confidence intervals
pm_mortality_data_df_2020, _ = mortality_function(pm_mortality_data_df_2020, relative_risk = 1.08)
_, pm_mortality_data_df_2020[['Attributable_Mortality_lower', 'Attributable_Mortality_Rate_lower']] = mortality_function(pm_mortality_data_df_2020, relative_risk  = 1.06)
_, pm_mortality_data_df_2020[['Attributable_Mortality_upper', 'Attributable_Mortality_Rate_upper']] = mortality_function(pm_mortality_data_df_2020, relative_risk  = 1.09)
_, _ = mortality_function(pm_mortality_data_df_2020, relative_risk = 1.17) # just to try



pm_mortality_data_df_2020.to_pickle('pm_mortality_data_df_2020_updated_total_not_RWC.pkl')

#pm_mortality_data_df_2020.to_pickle('pm_mortality_data_df_2020_updated.pkl')


# for the Di et al. version with assuming uniform racial distribution over age in each census tract

### Define relative risks
relative_risks = {
    'CI': ["middle", "lower", "upper"],
    'White': [1.063, 1.060, 1.065],
    'Black': [1.208, 1.199, 1.217],
    'Asian': [1.096, 1.075, 1.117],
    'Hispanic': [1.116, 1.100, 1.133],
    'American Indian': [1.100, 1.060, 1.140]
    }

relative_risk_df = pd.DataFrame(relative_risks).set_index("CI", drop = True)


pm_mortality_data_df_2020['di_relevant_population'] = \
    pm_mortality_data_df_2020['Asian'] + \
    pm_mortality_data_df_2020['Black'] + \
    pm_mortality_data_df_2020['American Indian'] + \
    pm_mortality_data_df_2020['Hispanic'] + \
    pm_mortality_data_df_2020['White']

di_races  = ['Asian', 'Black', 'American Indian', 'Hispanic', 'White']
for CI in ['middle', 'upper', 'lower']:
    race = di_races[0]
    relative_risk = float(relative_risk_df[relative_risk_df.index == CI][race].iloc[0])
    di_RR_weighted_sum = relative_risk *  pm_mortality_data_df_2020[race] / pm_mortality_data_df_2020['di_relevant_population']

    for race in di_races[1:]:
        relative_risk = float(relative_risk_df[relative_risk_df.index == CI][race].iloc[0])
        di_RR_weighted_sum += relative_risk * pm_mortality_data_df_2020[race] / pm_mortality_data_df_2020['di_relevant_population']

    pm_mortality_data_df_2020['di_RR_' + CI] = di_RR_weighted_sum



# calculations!
def di_mortality_function(pm_mortality_data_df, CI = 'middle'):
	pm_mortality_data_df = pm_mortality_data_df.copy(deep = True) # full copy so changes don't happen to the inputted df

	# divide by four because only three months of the year
	# 1.08 is per 10µg/m^3 so we divide by 10
	# real realtive risk as opposed to the relative risk function(concentration)
	pm_mortality_data_df['real_relative_risk_' + CI] = pm_mortality_data_df['di_RR_' + CI] ** (pm_mortality_data_df['concentrat'] / 10 /4) 

	# attributable fraction from relative risk
	pm_mortality_data_df['AF'] = (pm_mortality_data_df['real_relative_risk_' + CI] - 1) / pm_mortality_data_df['real_relative_risk']

	# attributable mortality using (tract population) * (tract all cause mortality rate over 25) * (RWC PM attributable fraction)
	pm_mortality_data_df['Attributable_Mortality'] = pm_mortality_data_df['Total'] * pm_mortality_data_df['overall_mortality_rate_over_25'] * pm_mortality_data_df['AF']

	# rate (population not included)
	pm_mortality_data_df['Attributable_Mortality_Rate'] = pm_mortality_data_df['overall_mortality_rate_over_25'] * pm_mortality_data_df['AF']

	# printing total estimated attributable mortalities for domain (CONUS) for the given RR
	print("Di CI:", CI, " - ", round(pm_mortality_data_df['Attributable_Mortality'].sum()))
	return pm_mortality_data_df, pm_mortality_data_df[['Attributable_Mortality', 'Attributable_Mortality_Rate']]

pm_mortality_data_df_2020_di, _ = di_mortality_function(pm_mortality_data_df_2020, CI = "middle")
_, pm_mortality_data_df_2020_di[['Attributable_Mortality_lower', 'Attributable_Mortality_Rate_lower']] = di_mortality_function(pm_mortality_data_df_2020_di, CI = "lower")
_, pm_mortality_data_df_2020_di[['Attributable_Mortality_upper', 'Attributable_Mortality_Rate_upper']] = di_mortality_function(pm_mortality_data_df_2020_di, CI = "upper")
pm_mortality_data_df_2020_di.to_pickle('pm_mortality_data_df_2020_di.pkl')



rwc_census_tract_baseline = import_rwc_shapefile(loc = 'census_tract_data/2016_rwc_census_tract_pm25.shp')

pd.merge(rwc_census_tract_baseline[['GISJOIN', 'geometry']], pm_mortality_data_df_2020_di, on = "GISJOIN")


### Define relative risks
relative_risks = {
    'CI': ["middle", "lower", "upper"],
    'White': [1.063, 1.060, 1.065],
    'Native_Hawaiian_Pacific_Islander': [1.073, 1.071, 1.075],
    'Other':  [1.073, 1.071, 1.075],
    'Two or More Races':  [1.073, 1.071, 1.075],
    'Black': [1.208, 1.199, 1.217],
    'Asian': [1.096, 1.075, 1.117],
    'Hispanic': [1.116, 1.100, 1.133],
    'American Indian': [1.100, 1.060, 1.140]
    }

relative_risk_df = pd.DataFrame(relative_risks).set_index("CI", drop = True)


# === SETTINGS ===

# --- Step 1: Aggregate different pop age by race census tract downloads into one DF
input_dir = "population_by_age_by_race"  # folder with all CSVs (e.g. B01001A.csv, B01001B.csv, etc.)

# Map from ACS table suffix to race
race_dict = {
    "B": "Black",
    "C": "American Indian",
    "D": "Asian",
    "E": "Native_Hawaiian_Pacific_Islander",
    "F": "Other", 
    "G": "Two or More Races", 
    "H": "White",
    "I": "Hispanic"
}

# === DEFINE AGE GROUPS (indices for ACS table structure) ===
age_groups = {
    "Under_5":      [3, 18],
    "5_to_9":       [4, 19],
    "10_to_14":     [5, 20],
    "15_to_17":     [6, 21],
    "18_to_19":     [7, 22],
    "20_to_24":     [8, 23],
    "25_to_29":     [9, 24],
    "30_to_34":     [10, 25],
    "35_to_44":     [11, 26],
    "45_to_54":     [12, 27],
    "55_to_64":     [13, 28],
    "65_to_74":     [14, 29],
    "75_to_84":     [15, 30],
    "85_and_over":  [16, 31]
}

import re
import os

# === FUNCTION: Convert GEOID to GISJOIN ===
def geoid_to_gisjoin(geoid):
    """Convert GEOID like '1400000US01001020100' → 'G0100010020100'"""
    m = re.search(r'US(\d{2})(\d{3})(\d{6})', str(geoid))
    if not m:
        return None
    state, county, tract = m.groups()
    return f"G{state}0{county}0{tract}"

# === MAIN LOOP ===
all_races = []

for file in os.listdir(input_dir):
    if not file.endswith(".csv"):
        continue

    race_letter = re.search(r'B01001([A-Z])', file)
    if not race_letter:
        continue
    race_letter = race_letter.group(1)
    race_name = race_dict.get(race_letter, f"Race_{race_letter}")

    print(f"Processing {file} as {race_name}...")

    df = pd.read_csv(os.path.join(input_dir, file), skiprows=[1])  # skip metadata row

    # Identify GEOID column
    geoid_col = next((c for c in df.columns if "GEO_ID" in c.upper()), None)
    if geoid_col is None:
        raise ValueError(f"No GEO_ID column found in {file}")

    # Convert all columns (except GEO_ID/NAME) to numeric safely
    for col in df.columns:
        if col not in [geoid_col, "NAME"]:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # Summarize population into consistent age bins (male + female)
    for age_label, idxs in age_groups.items():
        cols = [f"B01001{race_letter}_{i:03d}E" for i in idxs if f"B01001{race_letter}_{i:03d}E" in df.columns]
        if cols:
            df[age_label] = df[cols].sum(axis=1)

    # Keep GEOID + summarized age columns
    age_cols = list(age_groups.keys())
    df_out = df[[geoid_col] + age_cols].copy()
    df_out.rename(columns={geoid_col: "GEOID"}, inplace=True)
    df_out["race"] = race_name

    all_races.append(df_out)

# === COMBINE ALL RACES ===
pop_age_race = pd.concat(all_races, ignore_index=True)
pop_age_race["GISJOIN"] = pop_age_race["GEOID"].apply(geoid_to_gisjoin)# === CREATE GISJOIN ===
pop_age_race = pop_age_race[["GISJOIN", "GEOID", "race"] + list(age_groups.keys())] # === REORDER COLUMNS ===



# --- Step 2: Aggregate merged_data to pop_age_race age bins ---
import numpy as np

age_map = {
    "Under_5": ["0-5"],
    "5_to_9": ["5-9"],
    "10_to_14": ["10-14"],
    "15_to_17": ["15-17"],
    "18_to_19": ["18-19"],
    "20_to_24": ["20-21", "22-24"],
    "25_to_29": ["25-29"],
    "30_to_34": ["30-34"],
    "35_to_44": ["35-39", "40-44"],
    "45_to_54": ["45-49", "50-54"],
    "55_to_64": ["55-59", "60-64"],
    "65_to_74": ["65-69", "70-74"],
    "75_to_84": ["75-79", "80-84"],
    "85_and_over": ["85+"]
}

# start with GISJOIN only
mortality_data_agg = merged_data[["GISJOIN"]].copy()

for broad, fine in age_map.items():
    pop_cols  = [f"{a}_population" for a in fine]
    mort_cols = [f"{a}_mortality"  for a in fine]
    
    # total population in that broad age bin
    pop_sum = merged_data[pop_cols].sum(axis=1)
    
    # population-weighted average mortality
    mort_weighted = (merged_data[pop_cols].values * merged_data[mort_cols].values).sum(axis=1) / pop_sum.replace(0, np.nan)
    
    # assign new columns
    mortality_data_agg[f"{broad}_population"] = pop_sum
    mortality_data_agg[f"{broad}_mortality"]  = mort_weighted


# --- Step 3: Reshape mortality_data_agg to long format ---
pop_cols  = [c for c in mortality_data_agg.columns if c.endswith("_population")]
mort_cols = [c for c in mortality_data_agg.columns if c.endswith("_mortality")]

# Melt to long form
pop_long = mortality_data_agg.melt(id_vars="GISJOIN",
                                   value_vars=pop_cols,
                                   var_name="age_group",
                                   value_name="total_population")
mort_long = mortality_data_agg.melt(id_vars="GISJOIN",
                                    value_vars=mort_cols,
                                    var_name="age_group",
                                    value_name="mortality_rate")

# Clean up age group labels
pop_long["age_group"]  = pop_long["age_group"].str.replace("_population", "", regex=False)
mort_long["age_group"] = mort_long["age_group"].str.replace("_mortality", "", regex=False)

# Merge population and mortality into one long table
mortality_data_long = pop_long.merge(mort_long, on=["GISJOIN", "age_group"])
mortality_data_long = mortality_data_long[["GISJOIN", "age_group", "total_population", "mortality_rate"]]
mortality_data_long.head()

# --- Step 4: Reshape pop_age_race to long and then wide ---

# Melt so age groups become rows
pop_race_long = pop_age_race.melt(
    id_vars=["GISJOIN", "GEOID", "race"],
    var_name="age_group",
    value_name="race_population"
)
# Pivot to make each race its own column
pop_race_wide = (
    pop_race_long
    .pivot_table(index=["GISJOIN", "age_group"], 
                 columns="race", 
                 values="race_population", 
                 aggfunc="sum")
    .reset_index()
)
# Clean column index after pivot
pop_race_wide.columns.name = None
pop_race_wide = pop_race_wide[["GISJOIN", "age_group"] + # final tidy ordering
                               [c for c in pop_race_wide.columns if c not in ["GISJOIN", "age_group"]]]


# --- Step 5: Merge mortality and race-specific populations ---
mortality_age_race_df = mortality_data_long.merge(
    pop_race_wide,
    on=["GISJOIN", "age_group"],
    how="left"
)

mortality_age_race_df.head()

### --- Step 6: Merge in PM2.5 data ---
mortality_age_race_df_pm = mortality_age_race_df.merge(
    rwc_census_tract_2020[['GISJOIN', 'concentrat']],
    on='GISJOIN',
    how='left'
)

### --- Step 7: Calculate Di et al. weighted relative risk and attributable mortality ---

def calc_attributable_mortality_over25(mortality_age_race_df_pm, relative_risks, ci="middle"):
    """
    Compute attributable mortality for age groups >=25 only.
    """

    # ---- 0. Keep only 25+ ----
    df = mortality_age_race_df_pm[
        mortality_age_race_df_pm["age_group"].isin(['25_to_29', '30_to_34', '35_to_44', '45_to_54',
       '55_to_64', '65_to_74', '75_to_84', '85_and_over'])
    ].copy()

    # ---- 1. RR table ----
    rr_df = pd.DataFrame(relative_risks).melt(
        id_vars="CI",
        var_name="race",
        value_name="RR"
    )
    rr_ci = rr_df[rr_df["CI"] == ci][["race", "RR"]]

    # ---- 2. Race columns ----
    race_cols = [
        'American Indian', 'Asian', 'Black', 'Hispanic',
        'Native_Hawaiian_Pacific_Islander', 'Other',
        'Two or More Races', 'White'
    ]

    # ---- 3. Reshape race populations long ----
    df = df.melt(
        id_vars=[
            'GISJOIN', 'age_group', 'total_population',
            'mortality_rate', 'concentrat'
        ],
        value_vars=race_cols,
        var_name='race',
        value_name='race_population'
    )

    # ---- 4. Merge RR ----
    df = df.merge(rr_ci, on="race", how="left")

    # ---- 5. Compute real RR ----
    df["real_RR"] = df["RR"] ** (df["concentrat"] / 10 / 4)

    # ---- 6. AF ----
    df["AF"] = (df["real_RR"] - 1) / df["real_RR"]

    # ---- 7. Attributable mortality ----
    df["attributable_mort"] = (
        df["race_population"] *
        df["mortality_rate"] *
        df["AF"]
    )

    df["attributable_rate"] = df["mortality_rate"] * df["AF"]

    return df


mort25_mid = calc_attributable_mortality_over25(mortality_age_race_df_pm, relative_risks, ci="middle")
mort25_low = calc_attributable_mortality_over25(mortality_age_race_df_pm, relative_risks, ci="lower")
mort25_high = calc_attributable_mortality_over25(mortality_age_race_df_pm, relative_risks, ci="upper")

tract_low = mort25_low.groupby("GISJOIN")["attributable_mort"].sum().rename("Attributable_Mortality_lower")
tract_mid = mort25_mid.groupby("GISJOIN")["attributable_mort"].sum().rename("Attributable_Mortality_middle")
tract_up  = mort25_high.groupby("GISJOIN")["attributable_mort"].sum().rename("Attributable_Mortality_upper")

mortality_by_tract = pd.concat([tract_low, tract_mid, tract_up], axis=1).reset_index()

mortality_by_tract = pd.merge(mortality_by_tract, 
                                              pm_mortality_data_df_2020[['GISJOIN', 'population_over_25']], 
                                              on="GISJOIN", 
                                              how="left")

mortality_by_tract["Attributable_Mortality_Rate_lower"]  = (
    mortality_by_tract["Attributable_Mortality_lower"]  / mortality_by_tract["population_over_25"] * 100_000
)
mortality_by_tract["Attributable_Mortality_Rate_middle"] = (
    mortality_by_tract["Attributable_Mortality_middle"] / mortality_by_tract["population_over_25"] * 100_000
)
mortality_by_tract["Attributable_Mortality_Rate_upper"]  = (
    mortality_by_tract["Attributable_Mortality_upper"]  / mortality_by_tract["population_over_25"] * 100_000
)

del mortality_by_tract['population_over_25']

pm_mortality_data_df_2020_di_each_race =  pd.merge(rwc_census_tract_2020, merged_data, on = "GISJOIN")

pm_mortality_data_df_2020_di_each_race = pm_mortality_data_df_2020_di_each_race.merge(
    mortality_by_tract,
    on="GISJOIN",
    how="left"
)

pm_mortality_data_df_2020_di_each_race.to_pickle('pm_mortality_data_df_2020_di_each_race.pkl')