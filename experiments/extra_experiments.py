import json
import pandas as pd

from generallucj import LUCJ
from itertools import product
from contextlib import contextmanager
import sys, os

@contextmanager
def suppress_stdout():
    with open(os.devnull, "w") as devnull:
        old_stdout = sys.stdout
        sys.stdout = devnull
        try:  
            yield
        finally:
            sys.stdout = old_stdout

def write_molecule(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, iterations, n_batches, samples_per_batch, max_davidson_cycles, layers):
    result = []
    skipped = []
    
    for shot, batch, sample, cycle, iteration, layer in product(shots, n_batches, samples_per_batch, max_davidson_cycles, iterations, layers):
        qc = LUCJ(path,
            basis,
            symmetry,
            n_froz,
            device=device,
            shots=shot,
            active_space=active_space,
            spin_sq=spin_sq,
            open_shell=(spin_sq!=0),
            charge=charge,
            distributed=distributed,
            layers=layer,
            instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac')

        # try:
        counts, e_hist, s_hist, occupancy_hist = qc(iteration, batch, sample, cycle)
        
        result.append({
            'molecule': molecule,
            'basis': basis,
            'samples_per_batch': sample,
            'shots': shot,
            'iterations': iteration,
            'max_davidson_cycles': cycle,
            'n_batches': batch,
            'e_hist': e_hist.tolist(),
            's_hist': s_hist.tolist(),
            'occupancy_hist': [occ.tolist() for occ in occupancy_hist],
            'depth': layer
        })
        print(f"Successfully wrote {molecule} in {basis} basis")
        ''' except Exception as e: 
            print(f"\n\nERROR: {e}.")
            print(f"Skipping {molecule} in {basis} basis\n")
            skipped.append((molecule, basis, sample, shot, iteration, cycle, batch, layer))
        finally:
            break '''
    return result, skipped

def write_molecules(read, write, device='statevector', distributed=False, shots=[10], iterations=[10], n_batches=[5], samples_per_batch=[20000], max_davidson_cycles=[200], layers=[1], entries=None):
    df = pd.read_excel(read, sheet_name='Sheet1')
    
    results = []
    skipped = []
    if entries == None:
        entries = range(df.shape[0])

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
        
        # with suppress_stdout():
        res, skip = write_molecule(molecule, basis, path, symmetry, n_froz, active_space, spin_sq, charge, device, distributed, shots, iterations, n_batches, samples_per_batch, max_davidson_cycles, layers)
        results.extend(res)
        skipped.extend(skip)
        print(f'{i+1} OUT OF {len(entries)}')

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
                json.dump([{'molecule': s[0],'basis': s[1],'samples_per_batch': s[2],'shots': s[3],'iterations': s[4],'max_davidson_cycles': s[5],'n_batches': s[6],'depth': s[7]} for s in skipped], f2)
            f2.close()
    elif (filetype == "xlsx"):
        data = [[r['molecule'], r['basis'], r['samples_per_batch'], r['shots'], r['iterations'], r['max_davidson_cycles'], r['n_batches'], r['e_hist'], r['s_hist'], r['occupancy_hist'], r['depth']] for r in results]
        pd.DataFrame(data,columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','e_hist','s_hist','occupancy_hist','depth']).to_excel(write)
        if len(skipped) > 0:
            skipdata = [[s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]] for s in skipped]
            pd.DataFrame(skipdata, columns=['molecule','basis','samples_per_batch','shots','iterations','max_davidson_cycles','n_batches','depth']).to_excel(skipfile)
    else:
        print(f"File type must be .json or .xlsx. Returning results list instead of writing to file {write}")
        return results
    return len(skipped)

def jsontoexcel(file):
    try:
        with open(file, 'r') as f:
            results = json.load(f)
        f.close()
        excelfile = file[:-4] + "xlsx"
        with open(excelfile, 'w+b') as file:
            data = [[value for key, value in r.items()] for r in results]
            pd.DataFrame(data,columns=[key for key in results[0].keys()]).to_excel(file)
        file.close()
    except Exception as e:
        print(f"ERROR: {e} when attempting to write to {file}. Aborting.")
    finally:
        pass

def combineexcel(files, write, delete=False):
    if len(files) > 1:
        combined = pd.concat([pd.read_excel(file, sheet_name='Sheet1').loc[:, lambda df: ~df.columns.str.contains('^Unnamed')] for file in files], ignore_index=True)
        combined.to_excel(write)
    else:
        df = pd.read_excel(files[0], sheet_name='Sheet1')
        df.to_excel(write)
    return