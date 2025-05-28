#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 23 15:41:53 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec

import datetime
from qiskit_ibm_runtime import QiskitRuntimeService

from itertools import product

from generallucj import LUCJ

def moleculejob(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, layers):
    job = []
    
    for shot, layer in product(shots, layers):
        qc = LUCJ(path,
            basis,
            symmetry,
            n_froz,
            active_space = active_space,
            device=device,
            shots=shot,
            spin_sq=spin_sq,
            open_shell=(spin_sq!=0),
            charge=charge,
            distributed=distributed,
            layers=layer,
            instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac')
        tempjob = {'qc': qc, 'molecule': molecule, 'basis': basis, 'shots': shot, 'layers': layer}
        setup, coeff = qc.setupjob()
        setup = qc.setupjob()
        if type(setup) == dict:
            tempjob['job'] = {key: value.job_id() for key, value in setup.items()}
            tempjob['coeff'] = coeff[0]
            tempjob['overhead'] = coeff[1]
        else:
            tempjob['job'] = setup.job_id()
        job.append(tempjob)

    return job

def sendjobs(read, writejson=None, device='statevector', distributed=False, shots=[10], layers=[1], entries=None):
    df = pd.read_excel(read, sheet_name='Sheet1')
    
    if entries == None:
        entries = range(df.shape[0])
    jobs = []
    j = 1
    
            
    # TODO: rename n-accnes if excel file different name
    jobmetapath = { 
                'h2n_parameters.xlsx' : 'hydrogen-chains',
                'updated_diatomics_parameters.xlsx' : 'diatomics',
                'n-accness_parameters.xlsx' : 'n-accnes',
                'misc_parameters.xlsx' : 'misc'}

    df_meta = pd.DataFrame(columns=['jobid', 'backend', 'basis', 'layers', 'shots'])
    
    for i in entries:
        basis = df.at[i, 'basis']
        path = df.at[i, 'structure']
        symmetry = df.at[i, 'sym']
        n_froz = df.at[i, 'n_froz']
        spin_sq = df.at[i, 'spin_sq']
        charge = df.at[i, 'charge']

        start = path.find('/', path.find('molecules/') + 10)
        end = path.find('.xyz')
        molecule = path[start+1:end]
        
        active_space_string = df.at[i, 'active_space']
        start = active_space_string.find('(')
        end = active_space_string.find(')')
        indeces = active_space_string[start+1:end].split(',')
        active_space = range(int(indeces[0].strip()), int(indeces[1].strip()))
        
        try:
            job = moleculejob(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, layers)
        except:
            print(f"Skipping {molecule} in {basis} basis\n")
            break
        jobs.extend(job)
        
        print(f'{j} OUT OF {len(entries)}')
        
        if writejson == None:
            if distributed:
                jobmetafile = f'./results/LO/{jobmetapath[read]}/{molecule}.xlsx' 
            else:
                jobmetafile = f'./results/SingleQPU/{jobmetapath[read]}/{molecule}.xlsx'
                
            try:
                df_meta = pd.read_excel(jobmetafile)
            except:
                df_meta = pd.DataFrame(columns=['expid', 'jobid', 'backend', 'basis', 'layers', 'shots'])
            
            row = {'expid': [],
                'jobid': [],
                'backend': [],
                'basis': [],
                'layers': [],
                'shots': []}
            
            expid = datetime.datetime.now().strftime("%Y-%m-%d@%H.%M.%S")
            
            for subjob in job:
                # if device == 'fake' or device == 'statevector':
                #     backend = device
                    
                # else:
                #     backend = subjob['job'][0].backend().name()
                backend = device

                if distributed:
                    # for l in layers:
                    row['expid'].append(expid)
                    row['jobid'].append(subjob['job'][0])
                    row['backend'].append(backend)
                    row['basis'].append(basis)
                    row['layers'].append(layers[0])
                    row['shots'].append(shots[0])
                
                
                    row['expid'].append(expid)
                    row['jobid'].append(subjob['job'][1])
                    row['backend'].append(backend)
                    row['basis'].append(basis)
                    row['layers'].append(layers[0])
                    row['shots'].append(shots[0])
                    
                else:
                    row['expid'].append(expid)
                    row['jobid'].append(subjob['job'])
                    row['backend'].append(backend)
                    row['basis'].append(basis)
                    row['layers'].append(layers[0])
                    row['shots'].append(shots[0])
                    
            df_meta = pd.concat([df_meta, pd.DataFrame(row)], ignore_index=True)
            df_meta.to_excel(jobmetafile,  index=False)

        j += 1

    try:
        if writejson != None and writejson[-5:] == '.json':
            tempjobs = []
            for item in jobs:
                temp = item.copy()
                temp['qc'] = item['qc'].toJSON()
                tempjobs.append(temp)
            with open(writejson, 'w') as file:
                json.dump([job for job in tempjobs], file)
            file.close()
    except Exception as e:
        print(f"Error: {e} Writing to json didn't work")
        return jobs
    finally:
        return jobs

def writeresults(jobs, write,  iterations=[10], n_batches=[5], samples_per_batch=[20000], max_davidson_cycles=[200], append=True):
    results = []
    skipped = []
    
    for job, batch, sample, cycle, iteration in product(jobs, n_batches, samples_per_batch, max_davidson_cycles, iterations):
        
        basis = job['basis']
        molecule = job['molecule']
        shots = job['shots']
        layers = job['layers']
        
        qc = job['qc']

        try:
            counts = qc.getresults(job['job'])
            counts, e_hist, s_hist, occupancy_hist = qc.postprocess(counts, iteration, batch, sample, cycle)
            
            results.append({
                'molecule': molecule,
                'basis': basis,
                'samples_per_batch': sample,
                'shots': shots,
                'iterations': iteration,
                'max_davidson_cycles': cycle,
                'n_batches': batch,
                'e_hist': e_hist.tolist(),
                's_hist': s_hist.tolist(),
                'occupancy_hist': [occ.tolist() for occ in occupancy_hist],
                'depth': layers,
                # 'jobid': job.job_id(),
                # 'backend': job.backend().name(),
            })
            print(f"Successfully wrote {molecule} in {basis} basis")
        except Exception as e: 
            print(f"\n\nERROR: {e}.")
            print(f"Skipping {molecule} in {basis} basis\n")
            skipped.append({
                'molecule': molecule,
                'basis': basis,
                'samples_per_batch': sample,
                'shots': shots,
                'iterations': iteration,
                'max_davidson_cycles': cycle,
                'n_batches': batch,
                'depth': layers,
                # 'jobid': job.job_id(),
                # 'backend': job.backend().name(),
            })
        finally:
            pass
            
    ind = write.find('.')
    filetype = write[ind + 1:]

    skipfile = write[:ind] + '_skipped' + write[ind:]
    print(skipfile)
    
    if (filetype == "json"):
        with open(write, "w") as f:
            json.dump([ob for ob in results], f)
        f.close()
        if len(skipped) > 0:
            with open(skipfile, "w") as f2:
                json.dump([ob for ob in skipped], f2)
            f2.close()
    elif (filetype == "xlsx"):
        if append:
            try:
                df_meta = pd.read_excel(write)
            except:
                df_meta = pd.DataFrame(columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','e_hist','s_hist','occupancy_hist','depth'])
        
            data = [[r['molecule'], r['basis'], r['samples_per_batch'], r['shots'], r['iterations'], r['max_davidson_cycles'], r['n_batches'], r['e_hist'], r['s_hist'], r['occupancy_hist'], r['depth']] for r in results]
            pd.DataFrame(data,columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','e_hist','s_hist','occupancy_hist','depth'])
            
            df_meta = pd.concat([df_meta, pd.DataFrame(data)], ignore_index=True)
            df_meta.to_excel(write,  index=False)

            if len(skipped) > 0:
                try:
                    df_meta_skip = pd.read_excel(skipfile)
                except:
                    df_meta_skip = pd.DataFrame(columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','depth'])

                skipdata = [[r['molecule'], r['basis'], r['samples_per_batch'], r['shots'], r['iterations'], r['max_davidson_cycles'], r['n_batches'], r['depth']] for r in skipped]
                pd.DataFrame(skipdata,columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','depth'])

                df_meta_skip = pd.concat([df_meta_skip, pd.DataFrame(data)], ignore_index=True)
                df_meta_skip.to_excel(skipfile,  index=False)
        else:
            data = [[r['molecule'], r['basis'], r['samples_per_batch'], r['shots'], r['iterations'], r['max_davidson_cycles'], r['n_batches'], r['e_hist'], r['s_hist'], r['occupancy_hist'], r['depth']] for r in results]
            pd.DataFrame(data,columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','e_hist','s_hist','occupancy_hist','depth']).to_excel(write, index=False)
            if len(skipped) > 0:
                skipdata = [[r['molecule'], r['basis'], r['samples_per_batch'], r['shots'], r['iterations'], r['max_davidson_cycles'], r['n_batches'], r['depth']] for r in skipped]
                pd.DataFrame(skipdata,columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','depth']).to_excel(skipfile, index=False)
    else:
        print(f"File type must be .json or .xlsx. Returning results list instead of writing to file {write}")
        return results, skipped
    return len(skipped)

def unpackjobfile(read, structurefile):
    data = pd.read_excel(read)
    jobs = []

    service = QiskitRuntimeService(
        channel='ibm_quantum',
        instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'
    )

    df = pd.read_excel(structurefile)

    for i in data.index:
        ind = read[::-1].find('/')
        molecule = read[-1*ind:-5:]

        row = df.loc[df['basis'] == data.at[i, 'basis']]
        row = row.loc[row['structure'].str[-4-len(molecule):-4] == molecule]
        j = row.index[0]
        qc = LUCJ(row.at[j, 'structure'], data.at[i, 'basis'], sym=row.at[j, 'sym'], n_froz=row.at[j, 'n_froz'], active_space=eval(row.at[j, 'active_space']), open_shell=(row.at[j, 'spin_sq'] != 0), spin_sq=row.at[j, 'spin_sq'], charge=row.at[j, 'charge'], layers=data.at[i, 'layers'], shots=data.at[i, 'shots'], device=data.at[i, 'backend'])
        qc.circuitsetup()
        
        try:
            tempjob = {
                'qc': qc,
                'molecule': molecule,
                'basis': data.at[i, 'basis'], 
                'shots': data.at[i, 'shots'],
                'layers': data.at[i, 'layers'],
                'job': service.job(data.at[i, 'jobid'])
            }
            jobs.append(tempjob)
        except:
            print("Issue with finding job. Try contacting the owner of the account that ran it.")
        
    return jobs

def unpackjobfilejson(read):
    with open(read, 'r') as file:
        data = json.load(file)
    file.close()
    service = QiskitRuntimeService(
        channel='ibm_quantum',
        instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'
    )

    for item in data:
        params = item['qc']
        qc = LUCJ(**params)
        qc.circuitsetup()
        item['qc'] = qc
        
        temp = item['job']
        if type(temp) == dict:
            item['job'] = {int(key): service.job(value) for key, value in temp.items()}
        else:
            item['job'] = service.job(temp)
        
    return data

def plot_results(read, res=False,classical=None):
    df_si = pd.read_excel('results/SingleQPU/other/benzene_results.xlsx')
    df_lo = pd.read_excel('results/LO/other/benzene_results.xlsx')
    
    # basis1 = -230.668330415199
    if classical is not None:
        basis2 = -230.74673
        casscf = basis2
        # qUCCSD = -230.23
    
    
    # Plot energies
    # fig, axs = plt.subplots(1, 2, figsize=(12, 6))
    
    layers_si = []
    energy_si = []
    
    layers_lo = []
    energy_lo = []
    
    w, h = 12, 9
    
    fig = plt.figure(figsize=(w,h))
    gs = gridspec.GridSpec(ncols=w, nrows=h, figure=fig, hspace=1)
    
    if res:
        main_fig = fig.add_subplot(gs[:5,:])
        res_fig = fig.add_subplot(gs[5:7,:])
        dif_fig = fig.add_subplot(gs[7:,:])
        res_fig.grid('on')
        dif_fig.grid('on')
    else:
        main_fig = fig.add_subplot(gs[:,:])
    
    main_fig.grid('on')
    
    for i in df_si.index:
        layers_si.append(int(df_si.at[i, 'depth']))
        energy_si.append(np.average(eval(df_si.at[i, 'e_hist'])[0]))
        
    for i in df_lo.index:
        layers_lo.append(int(df_lo.at[i, 'depth']))
        energy_lo.append(np.average(eval(df_si.at[i, 'e_hist'])[0]))
        
    
    main_fig.plot(layers_si, energy_si, '-o', label='Single QPU', 
            color='xkcd:scarlet')
    main_fig.plot(layers_lo, energy_lo, '-o', label='Local Operations', 
            color='xkcd:reddish orange')
    
    # bz_e_ticks = [-230.18, -230.19, -230.20, -230.21, -230.22, -230.23, -230.24]
    # bz_l_ticks = [1, 2, 3, 4, 5, 6]
    # main_fig.set_yticks(bz_e_ticks)
    # main_fig.set_xticks(bz_l_ticks)
    
    main_fig.set_title("Approximated Ground State Energy vs Circuit Depth\n Benzene $C_6H_6$",
                       fontsize=18)
    #main_fig.set_xlabel("L")
    main_fig.set_ylabel(r"$E$ [$E_h$]", fontsize=14)
    main_fig.axhline(casscf, ls='--', color='xkcd:black', label='CASSCF')
    #main_fig.axhline(qUCCSD, ls='-.', color='xkcd:periwinkle', label='qUCCSD')
    main_fig.ticklabel_format(useOffset=False)
    main_fig.legend(loc='upper right')
    
    #res_si = np.array([e-casscf for e in energy_si])
    #res_lo = np.array([e-casscf for e in energy_lo])
    
    res_si = []
    for e in energy_si:
        res_si.append(e - casscf)
        
    res_lo = []
    for e in energy_lo:
        res_lo.append(e - casscf)
    
    res_del = np.array([s-l for s,l in zip(energy_si, energy_lo)])
    
    
    res_fig.plot(layers_si, res_si, '-o', ls='--', label='Single QPU', 
                 color='xkcd:scarlet')
    res_fig.ticklabel_format(useOffset=False)
    res_fig.plot(layers_lo, res_lo, '-o', ls='--', label='Local Operations',
                 color='xkcd:reddish orange')
    
    dif_fig.plot(layers_lo, res_del, '-o', ls='-.', label='Difference',
                 color='xkcd:lavender')
    
    dif_fig.set_xlabel("L", fontsize=14)
    res_fig.set_ylabel(r"$E-E_{\text{CASSCF}}$ [$E_h$]", fontsize=14)
    res_fig.legend(loc='upper right')
    
    dif_fig.set_ylabel(r"$E_{\text{Single}}-E_{\text{LO}}$ [$E_h$]", fontsize=14)
    dif_fig.ticklabel_format(useOffset=False)
    plt.show()

if __name__ == '__main__':
    plot_results('', res=True)