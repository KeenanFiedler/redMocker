import subprocess
import numpy as np
from time import time
import os
from concurrent.futures import ProcessPoolExecutor
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def my_parallel_command(command, target_directory):
    subprocess.run(command, shell=True, cwd = target_directory)


BASE = "/spiffball/kfiedler/compare_des/final/runs"

REPLACEMENTS = [
    (
        "vlim_bands: []",
        "vlim_bands:\n- i\n- r\n- g"
    ),
    (
        "vlim_depthfiles: []",
        "vlim_depthfiles: \n"
        "- /spiffball/kfiedler/sim_afterburns/depth_map_full_i.hs\n"
        "- /spiffball/kfiedler/sim_afterburns/depth_map_full_r.hs\n"
        "- /spiffball/kfiedler/sim_afterburns/depth_map_full_g.hs"
    ),
    (
        "vlim_nsigs: []",
        "vlim_nsigs: \n- 5.0\n- 5.0\n- 5.0"
    ),
    (
        "calib_run_min_nside: 1",
        "calib_run_min_nside: 32"
    ),
]

def edit_run_yml(run_index):
    src = os.path.join(BASE, str(run_index), "run", "run_default.yml")
    dst = os.path.join(BASE, str(run_index), "run", "run.yml")

    if not os.path.exists(src):
        print(f"  WARNING [{run_index}]: {src} not found — skipping")
        return False

    with open(src) as f:
        content = f.read()

    for old, new in REPLACEMENTS:
        if old not in content:
            print(f"  WARNING [{run_index}]: pattern not found — '{old}'")
        content = content.replace(old, new)

    with open(dst, "w") as f:
        f.write(content)

    os.remove(src)
    print(f"  ✓ [{run_index}]: run_default.yml → run.yml")
    return True

alpha=1.0881 
b_alpha = 0.3018
lamp_piv = 5.16
m1_piv = 13.0748
lamp_b = -0.5245
lamp_c = 1.8082
m1_b = 0.0199
variant = 'final'
alphastr = 'final'

"""
commands = []
targets = []
t1 = time()
builder = 'nice /spiffball/kfiedler/LCcHOD/compute_mocks ' + str(lamp_piv) + ' 0.2473 '
builder += str(np.log10((10**m1_piv)/10)) + ' ' + str(m1_piv) + ' ' + str(alpha) + ' 1 1 0.9 0.08 ' + str(lamp_b) + ' ' + str(lamp_c) + ' ' + str(m1_b) + ' ' +str(b_alpha) + ' '
builder += '/spiffball/kfiedler/LCcHOD/data/data_5000_0.1_0.8.h5 '
builder += '/spiffball/kfiedler/compare_des/' + alphastr + '/initial_sims/output_des_1000_' + variant + '.h5 /spiffball/kfiedler/LCcHOD/data/env_5000_0.1_0.8.h5'
commands.append(builder)
print(builder)
targets.append('/spiffball/kfiedler/LCcHOD')

cpus = 15
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()


########################
### RUN AFTERBURNERS ###
########################
commands = []
targets = []
t1 = time()
builder = 'nice python afterburners.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')

cpus = 20
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()


#######################
### RUN CATALOG GEN ###
#######################
commands = []
targets = []
t1 = time()

builder = 'nice python create_redmapper.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')
cpus = 20
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()


#######################
### RUN CATALOG GEN ###
#######################
commands = []
targets = []
t1 = time()

builder = 'nice python create_gal_cat.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des/best_fit')
cpus = 20
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()

#########################
### RUN PHOTOZ FINDER ###
#########################

commands = []
targets = []
t1 = time()

builder = 'nice python find_photoz.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')

cpus = 1
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()

################
### RUN CUTS ###
################

commands = []
targets = []
t1 = time()

builder = 'nice python cut.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')

cpus = 30
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()


##################
### Get RA/DEC ###
##################
commands = []
targets = []
t1 = time()
builder = 'nice python get_ra_dec.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')

cpus = 30
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()

##################
### RUN COUNTS ###
##################

commands = []
targets = []
t1 = time()
builder = 'nice python compute_counts.py ' + variant + ' ' + alphastr
commands.append(builder)
targets.append('/home/kfiedler/cHOD/compare_des')

cpus = 1
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()

#####################
### CAL REDMAPPER ###
#####################

commands = []
targets = []
t1 = time()
builder = 'nice python /spiffball/kfiedler/redmapper/bin/redmapper_calibrate.py -c cal.yml'
commands.append(builder)
targets.append('/spiffball/kfiedler/compare_des/final/runs/final/cal')

cpus = 1
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()

edit_run_yml('final')
"""
#####################
### RUN REDMAPPER ###
#####################

commands = []
targets = []
t1 = time()
builder = 'nice python run_redmapper.py'
commands.append(builder)
targets.append('/spiffball/kfiedler/compare_des/final/runs/final/run')

cpus = 1
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print()


commands = []
targets = []
t1 = time()

builder = 'nice python /spiffball/kfiedler/redmapper/bin/redmapper_consolidate_run.py -c run.yml -l 5 -v 0.5'
commands.append(builder)
targets.append('/spiffball/kfiedler/compare_des/final/runs/final/run')

cpus = 20
print("Starting Runs")

with ProcessPoolExecutor(max_workers = cpus) as executor:
    futures = executor.map(my_parallel_command, commands, targets)
print("Finished!")
print()
print()
print("--- %s minutes ---" % ((time() - t1)/60))
print()
print() 
