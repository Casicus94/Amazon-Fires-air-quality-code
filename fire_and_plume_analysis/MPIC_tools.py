'''
=========================================================================================================
=========================================================================================================
Monday, 22nd of May, 2023: This is a script that I will use to store functions that I use in my MPIC work.
=========================================================================================================
=========================================================================================================

Update Log:
-29th of June, 2023: Moved several old functions to a new "archived" section, added "_ARCHIVED" to the end
of their names. Synced with Levante version.
-1st of September, 2023: Adding a different version of linebreak() which takes an empty input,
and automatically uses '-' for the linebreak character.
-11th of October, 2023: Added function to automatically add commas to an integer, synced with local version.
-19th of March, 2023: Added function to obtain GBD country code dictionary.
'''
import os
import numpy as np
import xarray as xr
from netCDF4 import Dataset, date2num
#------------------------------------------------------------------------------------------
def hex_colors(description):
    hex_dictionary={'deep_purple':'#622774',
    'sea_green':'#008080',
    'deep_sky_blue':'#6cc0e5',
    'twilight_blue':'#4569af',
    'blood_red':'#cc0000',
    'royal_blue':'#2e66a1',
    'deep_orange':'#F15628',
    'dark_orange':'#F15628',
    'purple':'#A020F0',
    'black':'black'}
    color=hex_dictionary[description]
    return color
#------------------------------------------------------------------------------------------
#Read in the departments of Columbia from a .csv file, store as dictionaries
def get_columbia_departments_dictionaries(file_path):
    departments_dictionary_by_code={}
    departments_dictionary_by_name={}
    with open(file_path) as file:
        next(file)  # Skip the first row
        for row in file:
            split_row = row.split(',')
            department_name = split_row[0].strip()
            department_name = department_name.lower()
            department_code = int(split_row[1].strip())
            departments_dictionary_by_code[department_code] = department_name
            departments_dictionary_by_name[department_name] = department_code
    return departments_dictionary_by_code,departments_dictionary_by_name
#------------------------------------------------------------------------------------------
#Read in the departments of Columbia from a .csv file, store as lists
def get_columbia_departments_lists(file_path):
    department_names=[]
    department_IDs=[]
    with open(file_path) as file:
        next(file)
        for row in file:
            split_row = row.split(',')
            department_name = split_row[0].strip()
            department_name = department_name.lower()
            department_ID = int(split_row[1].strip())
            department_names.append(department_name)
            department_IDs.append(department_ID)
    return department_names,department_IDs
#------------------------------------------------------------------------------------------
#Read in the department-level population data for Columbia
def get_columbia_population(file_path):
    departments_dictionary_by_code,departments_dictionary_by_name=get_columbia_departments_dictionaries('/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Health/departments_list.csv')
    population_dictionary={}
    for department_code in departments_dictionary_by_code:
        population_dictionary[departments_dictionary_by_code[department_code]]={}
    with open(file_path) as file:
        n=0
        department_indices={}
        for row in file:
            split_row = row.split(',')

            if n==0: #Get the department names and order, according to this population file
                for i in range(1,len(split_row)):
                    department_name=split_row[i].strip()
                    #Change to all lowercase
                    department_name=department_name.lower()
                    department_indices[i]=department_name

            else:
                age_group=split_row[0].strip()
                #Remove the 'Ages_' at the front of the age group
                age_group=age_group[5:]
                #Change the >= for 85+
                if age_group=='>=85':
                    age_group='85+'

                #Loop over an index for the number of remaining columns in the row
                for i in range(1,len(split_row)):
                    department_index=i
                    department_name=department_indices[i]
                    population=int(float(split_row[i].strip()))
                    population_dictionary[department_name][age_group]=population
            n+=1
    return population_dictionary
#-----------------------------------------------------------------------------------------
#Read in the mortality data for Columbia
def get_columbia_mortality(file_path):

    mortality_dictionary={}
    with open(file_path) as file:
        next(file)  # Skip the first row
        for row in file:
            split_row = row.split(',')
            department=split_row[0].strip()
            #Lowercase all letters in the department name
            department=department.lower()
            age_group=split_row[1].strip()
            #Remove the 'Ages_' at the front of the age group
            age_group=age_group[5:]
            #Change the >= for 95+
            if age_group=='>=95':
                age_group='95+'
            #Column two is skipped (it's the total for ALL diseases, even those not considered)
            mortality_IHD=float(split_row[3].strip())
            mortality_CEV=float(split_row[4].strip())
            mortality_COPD=float(split_row[5].strip())
            mortality_LC=float(split_row[6].strip())
            mortality_LRI=float(split_row[7].strip())
            mortality_DM=float(split_row[8].strip())
            #If this department is not already in the dictionary, add it
            if department not in mortality_dictionary:
                mortality_dictionary[department]={}
            #Add this age group to the dictionary
            mortality_dictionary[department][age_group]={}
            #Add the disease specific mortalities to the dictionary
            mortality_dictionary[department][age_group]['IHD']=mortality_IHD
            mortality_dictionary[department][age_group]['CEV']=mortality_CEV
            mortality_dictionary[department][age_group]['COPD']=mortality_COPD
            mortality_dictionary[department][age_group]['LC']=mortality_LC
            mortality_dictionary[department][age_group]['LRI']=mortality_LRI
            mortality_dictionary[department][age_group]['DM']=mortality_DM
    return mortality_dictionary
#------------------------------------------------------------------------------------------
def dataset_info(dataset,pause):
    #Check that 'dataset' is indeed an xarray dataset
    if not isinstance(dataset,xr.Dataset):
        print('Note! Input to dataset_info function is not an xarray dataset.')
        print('Printing type and shape of input:')
        print(f'Type: {type(dataset)}')
        print(f'Shape: {dataset.shape}')

    else:
        #Print the dimensions
        print('Dimensions:')
        for dimension in dataset.dims:
            print(f'{dimension}: {dataset.dims[dimension]}')
        linebreak('-')
        #Print the variables
        print('Variables:')
        for variable in dataset.variables:
            print(f'{variable}: {dataset.variables[variable].shape}')
        linebreak('-')

    if pause == True:
        press_enter_to_continue()
#------------------------------------------------------------------------------------------
def get_GBD_codes_dictionary():
    country_codes_directory='/work/mm0062/b302085/gini/scripts/'
    country_codes_file_name='all_country_codes.csv'
    country_codes_file=f'{country_codes_directory}{country_codes_file_name}'

    n=0
    GBD_codes_dictionary={}
    with open (country_codes_file) as file:
        for row in file:
            if n!=0:
                split_row=row.split(',')
                GBD_code=int(split_row[2])
                country_name=split_row[5]
                if GBD_code!='0':
                    GBD_codes_dictionary[GBD_code]=country_name
            n+=1
    return GBD_codes_dictionary
#------------------------------------------------------------------------------------------
def read_gini_baseline_csv(file_name):
    baseline={}
    with open(file_name) as file:
        n=0
        for row in file:
            if n!=0:
                split_row=row.split(',')
                region=split_row[0].strip()
                gini=float(split_row[1].strip())
                baseline[region]=gini
            n+=1
    return baseline
#------------------------------------------------------------------------------------------
def read_gini_csv(file_name):
    gini_lower  = {}
    gini_middle = {}
    gini_upper  = {}
    with open(file_name) as file:
        n=0
        for row in file:
            if n!=0:
                split_row=row.split(',')
                region=split_row[0].strip()
                gini_lower[region]=[]
                gini_middle[region]=[]
                gini_upper[region]=[]
                #Iterate through the remaining columns
                for i in range(1,len(split_row)):
                    if i%3==1:
                        gini_lower[region].append(float(split_row[i].strip()))
                    elif i%3==2:
                        gini_middle[region].append(float(split_row[i].strip()))
                    elif i%3==0:
                        gini_upper[region].append(float(split_row[i].strip()))
            n+=1

    return gini_lower,gini_middle,gini_upper
#------------------------------------------------------------------------------------------
def read_GBD_regions(file_name):
    GBD_regions={}
    with open(file_name) as file:
        for row in file:
            countries=[]

            split_row=row.split(',')
            region=split_row[0].strip()

            for i in range(1,len(split_row)):
                country=int(split_row[i].strip())
                countries.append(country)

            GBD_regions[region]=countries
    return GBD_regions
#------------------------------------------------------------------------------------------
def get_country_lat_lon_ranges():
    country_ranges = {
    'USA':           {'latitude': (20, 50),   'longitude': (-130, -60)},
    'Canada':        {'latitude': (40, 70),   'longitude': (-140, -50)},
    'Brazil':        {'latitude': (-30, 10),  'longitude': (-70, -35)},
    'Australia':     {'latitude': (-40, -10), 'longitude': (110, 155)},
    'China':         {'latitude': (20, 45),   'longitude': (100, 125)},
    'India':         {'latitude': (8, 35),    'longitude': (68, 98)},
    'Russia':        {'latitude': (45, 75),   'longitude': (20, 180)},
    'Argentina':     {'latitude': (-55, -20), 'longitude': (-75, -55)},
    'South Africa':  {'latitude': (-35, -20), 'longitude': (15, 35)},
    'United Kingdom':{'latitude': (50, 60),   'longitude': (-10, 2)},
    'Mexico':        {'latitude': (15, 30),   'longitude': (-120, -80)},
    'Germany':       {'latitude': (47, 55),   'longitude': (5, 15)},
    'France':        {'latitude': (42, 51),   'longitude': (-5, 8)},
    'Italy':         {'latitude': (36, 47),   'longitude': (6, 19)},
    'Japan':         {'latitude': (24, 46),   'longitude': (123, 146)},
    'Saudi Arabia':  {'latitude': (15, 32),   'longitude': (34, 56)},
    'Egypt':         {'latitude': (22, 32),   'longitude': (25, 35)},
    'Nigeria':       {'latitude': (4, 14),    'longitude': (3, 15)},
    'Spain':         {'latitude': (36, 44),   'longitude': (-10, 4)},
    'Indonesia':     {'latitude': (-12, 7),   'longitude': (95, 141)},
    'Turkey':        {'latitude': (36, 42),   'longitude': (26, 45)},
}
    return country_ranges

#------------------------------------------------------------------------------------------
def print_files(file_list):
    #Print the name of the variable
    
    for file in file_list:
        print(file)
    return
def print_to_file(file_name, string):
    print(string)
    #Create the file if it doesn't exist, and append to it if it does exist
    if not os.path.exists(file_name):
        file=open(file_name,'w')
        file.write(string)
        file.write('\n')
        file.close()
    else:
        file=open(file_name,'a')
        file.write(string)
        file.write('\n')
        file.close()
    return
    #------------------------------------------------------------------------------------------
def linebreak_to_file(file_name, string):
    print(string*80)
    file=open(file_name,'a')
    file.write(string*80)
    file.write('\n')
    file.close()
    return
#------------------------------------------------------------------------------------------
#Takes an arbitrary integer and converts it to a string with comma separators every three
#digits, e.g. 123456789 -> 123,456,789
def add_commas(n):
    # Convert the number to a string
    number_string = str(n)
    
    # Separate the integer and decimal parts (if any)
    parts = number_string.split('.')
    integer_part = parts[0]
    decimal_part = parts[1] if len(parts) > 1 else ''

    # Handle the sign separately
    sign = ''
    if integer_part[0] == '-':
        sign = '-'
        integer_part = integer_part[1:]
    
    # Initialize an empty result string for the integer part
    integer_result = ''
    
    # Track the number of digits processed
    count = 0
    
    # Start from the right end of the integer part and iterate in reverse
    for digit in reversed(integer_part):
        # Add a comma every three digits, except at the beginning
        if count > 0 and count % 3 == 0:
            integer_result = ',' + integer_result
        integer_result = digit + integer_result
        count += 1
    
    # Combine the sign and the formatted integer part
    formatted_integer_part = sign + integer_result
    
    # Combine the integer and decimal parts with a period
    if decimal_part:
        formatted_number = formatted_integer_part + '.' + decimal_part
    else:
        formatted_number = formatted_integer_part
    
    return formatted_number
#------------------------------------------------------------------------------------------
#Gets a dictionary with the BMR age IDs as keys and the BMR age group midpoint age as values
def get_BMR_age_groups():

    age_groups={
        1:2.5,
        6:7.5,
        7:12.5,
        8:17.5,
        9:22.5,
        10:27.5,
        11:32.5,
        12:37.5,
        13:42.5,
        14:47.5,
        15:52.5,
        16:57.5,
        17:62.5,
        18:67.5,
        19:72.5,
        20:77.5,
        30:82.5,
        31:87.5,
        32:92.5,
        235:97.5,
    }
#------------------------------------------------------------------------------------------
def read_region_list(file_name):

    #OPEN 
    file = open(file_name, 'r')

    #output array
    output_countries=[]
    output_countries.append([])# region name
    output_countries.append([])# region composition

    #Read in the lines of the .txt file
    file.seek(0)
    data = file.readlines()

    for line_index,line in enumerate(data):
        line=line.strip()
        if not line.startswith("#"):
           columns = line.split(',')
           region=columns[0]
           linebreak('=')
           output_countries[0].append(region)
           composition = []
           for country_index in range(1,len(columns)):
                   composition.append(float(columns[country_index]))
           output_countries[1].append(composition)
    file.close() 

    return output_countries
#===================================================================================================
def read_country_list(file_name):
   
   #Open the .txt file
   file = open(file_name, 'r')

   #Declare output arrays
   output_name=[]# country names
   output_ID=[]# country_IDs

   #Go to first line
   file.seek(0)

   #Skip first line
   data = file.readlines()[1:]

   #Iterate through the lines of the file
   for line_index,line in enumerate(data):
      line=line.strip()
      
      #Skip header lines
      if not line.startswith('#'):
         columns = line.split('|')

         #Exclude countries that have already been added to the output arrays
         #Use UNSDCODE (columns[4]), not GBDCODE (columns[3]): GBD groups small
         #overseas territories under their metropole's code (e.g. France and
         #French Guiana share GBD 80), which mislabels/collapses them when
         #matched against country_codes_lonlat.nc's 'GBD' variable. UNSDCODE
         #gives each territory its own distinct code.
         if float(columns[4]) not in output_ID:
            output_name.append(columns[5])
            output_ID.append(float(columns[4]))
   file.close() 

   return output_name, output_ID
#------------------------------------------------------------------------------------------
def read_country_list_OLD(file_name):
    import numpy as np
    #OPEN 
    file = open(file_name, 'r')

    #output array
    country_names=[]# country name
    country_IDs=[]# country_id

    #dimension (number countries)
    file.seek(0)
    data = file.readlines()[1:] #skip first line

    for line_index,line in enumerate(data):
        line=line.strip()
        if not line.startswith("#"):
           columns = line.split(',')
           if np.float64(columns[1]) not in country_IDs: 
              country_names.append(columns[5])
              country_IDs.append(np.float64(columns[1]))
    file.close() 

    return country_names, country_IDs
#------------------------------------------------------------------------------------------
def begin():
    for i in range (50):
        print('')
    print('=============================')
    print('Beginning.')
    print('=============================')
    return
#------------------------------------------------------------------------------------------
def binary_query(x):
    print(x)
    query=input('Type y/n: ')
    if query == 'y':
        return True
    elif query == 'n':
        return False
#------------------------------------------------------------------------------------------
def press_enter_to_continue():
    dummy_input=input('Press Enter to continue, or x to quit.')
    print('='*50)
    if dummy_input == 'x' or dummy_input == 'X':
        exit()
    return
#------------------------------------------------------------------------------------------
def linebreak(*args):
    if len(args)==0:
        print('-'*80)
    else:
        print(args[0]*80)
    return
#------------------------------------------------------------------------------------------