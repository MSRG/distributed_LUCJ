from datetime import date, datetime
import pandas as pd
import sqlite3 as sql
import time
import shutil
import os
import json
from qiskit_ibm_runtime import QiskitRuntimeService
from qiskit_ibm_runtime.exceptions import RuntimeJobNotFound
import copy

class Write_SQL:

    def __init__(self) -> None:
        self.connection = None

    def raw_sql_query(self, sql, num='*'):
        try:
            cursor = self.connection.cursor()
            cursor.execute(sql)
            if num == 1:
                result = cursor.fetchone()
                
            elif isinstance(num, int):
                result = cursor.fetchmany(num)
                
            elif num == '*':
                result = cursor.fetchall()
        
            return result
            
        except Exception as e:
            print(e)
            return False
        finally: cursor.close()

    def df_from_table(self, table_name, index_col=None, filters=None):
        if filters is None:
            return pd.read_sql_query(f'SELECT * FROM {table_name}', 
                                     self.connection, index_col=index_col)
        
        else:
            try:
                df = pd.read_sql_query(f'SELECT * FROM {table_name} WHERE {filters}', 
                                         self.connection,
                                         index_col=index_col)
                return df
            except Exception as e:
                print(f'Invalid Query | {e}')
                return False
            
    def connect(self, dbname: str) -> bool:
        """Establish a connection to the database <dbname>, and assign it to the
        instance attribute <connection>.

        Return True if the connection was made successfully, False otherwise.
        I.e., do NOT throw an error if making the connection fails.
        """
        try:
            self.connection = sql.connect(dbname)
            return True
        except Exception as e: 
            print(e)
            return False

    def disconnect(self) -> bool:
        """Close this instance's connection to the database.

        Return True if closing the connection was successful, False otherwise.
        I.e., do NOT throw an error if closing the connection fails.
        """
        try:
            self.connection.close()
            return True
        except Exception as e:
            print(e)
            return False

        
    def writemolecule(self, name: str, file: str):
        
        
        if file[file.find('.'):] != '.xlsx':
            print("File must be excel (.xlsx). Please provide a different file.")
            return False
        try:
            with open(file, 'r') as f:
                # Checking to ensure readability
                pass
            f.close()
        except Exception as e: 
            print(e)
            print("Excel file cannot be opened.")
            return False

        try:
            cursor = self.connection.cursor()

            cursor.execute("""SELECT file FROM Molecule WHERE name = ?;""", [name])
            result = cursor.fetchone()
            if result is not None and result[0] == file:
                return True

            if result is not None:
                print("Molecule already exists with a different file.")
                return False

            cursor.execute("INSERT INTO Molecule VALUES (?, ?);", [name, file])
            return True
        except Exception as e:
            print(e)
            return False
        finally: cursor.close()
    
    def readmolecule(self, name):
        try:
            cursor = self.connection.cursor()
            cursor.execute(f"SELECT * FROM Molecule WHERE name=?;", [name])

            return cursor.fetchall()
        except Exception as e: 
            print(e)
            return
        
    def readbasis(self, name, basis):
        try:
            cursor = self.connection.cursor()
            cursor.execute(f"SELECT * FROM MoleculeBasis WHERE name=? and basis=?;", [name, basis])

            return cursor.fetchall()
        except Exception as e: 
            print(e)
            return

    def writebasis(self, name: str, basis: str):
        try:
            cursor = self.connection.cursor()
            cursor.execute("""SELECT file FROM Molecule WHERE name = ?;""", [name])
            file = cursor.fetchone()

            if file is None:
                print(f"Molecule {name} does not exist; please use writemolecule to provide correct file.")
                return False
            
            file = file[0]

            if file[file.find('.'):] != '.xlsx':
                print(f"File not excel file. Please update molecule {name} with excel file path.")
                return False

            df = pd.read_excel(file)
            molecule = df.loc[df['structure'].str[-5-len(name):-4] == f'/{name}']
            row = molecule.loc[molecule['basis'] == basis]
            ind = row.index
            if len(ind) == 0:
                print(f"No row found in {file} with molecule {name} in {basis} basis")
                return False
            if len(ind) != 1:
                print(f"Multiple rows found in {file} with molecule {name} in {basis} basis: {row}")
                return False

            cursor.execute("INSERT INTO MoleculeBasis (name, basis, entry) VALUES (?, ?, ?);", [name, basis, int(ind[0])])
            return True
        except Exception as e:
            print(e)
            return False
        finally: cursor.close()

    def commit(self):
        try:
            self.connection.commit()
            return True
        except Exception as e:
            print(e)
            return False
    
    def rollback(self):
        try:
            self.connection.rollback()
            return True
        except Exception as e:
            print(e)
            return False

    def _checkvalidjob(self, job: str | dict, cursor: sql.Cursor):
        if type(job) == dict:
            # Distributed
            job0 = job[0]
            job1 = job[1]

            cursor.execute("SELECT job1 FROM DistributedJob WHERE job0 = ?;", [job0])
            
            result = cursor.fetchone()
            if result is None or result[0][0] != job1:
                print("Jobs not in database. Please insert using writejob.")
                return False
        elif type(job) ==  str:
            cursor.execute("SELECT job FROM Job WHERE job = ?;", [job])
            result = cursor.fetchone()
            if result is None:
                print("Job not in database. Please insert using writejob.")
                return False
        else: 
            print(f"Invalid job format. Expected dict or str but got {type(job)}")
            return False
        return True



    def writejob(self, molecule: str, basis: str, shots: int, layers: int, job: str | dict, active_space: list[int], device:str='real', overhead:float=None, 
                 depth:int=None, qubit_count:int=None, two_qubit_depth:int=None, optimization_level:int=None, layout:str=None, two_qubit_count: int = None, cuts:int=None,
                 lowest_cost: bool=None, alpha_depth: int = None, beta_depth: int = None, alpha_qubit_count: int = None, beta_qubit_count: int = None, alpha_two_qubit_depth: int = None, 
                 beta_two_qubit_depth: int = None, alpha_two_qubit_count: int = None, beta_two_qubit_count: int = None, datetime = datetime.now(), subexperiments=None):
        # try:
        cursor = self.connection.cursor()

        active_space = list(active_space)
        active_space.sort()
        active_start = active_space[0]
        active_stop = active_space[-1]

        cursor.execute("""SELECT mid FROM MoleculeBasis WHERE name = ? and basis = ?;""", [molecule, basis])
        mid = cursor.fetchone()
        if mid is None:
            result = self.writebasis(molecule, basis)
            if not result:
                print("Could not find molecule in specified basis within the database. Please add it with writemolecule.")
                return False
            cursor.execute("""SELECT mid FROM MoleculeBasis WHERE name = ? and basis = ?;""", [molecule, basis])
            mid = cursor.fetchone()

        distributed = (type(job) == dict)
        if distributed:
            job0 = job[0]
            job1 = job[1]
            cursor.execute("""INSERT INTO Job (job, molecule, shots, layers, distributed, device, active_space_lower, active_space_upper, 
                            depth, qubit_count, two_qubit_depth, optimization_level, layout, two_qubit_count, date_run) 
                            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);""", 
                            [job0, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, layout, two_qubit_count, datetime])
            cursor.execute("INSERT INTO DistributedJob VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", [job0, job1, overhead, cuts, lowest_cost, alpha_depth, beta_depth, alpha_qubit_count, 
                                                                                                            beta_qubit_count, alpha_two_qubit_depth, beta_two_qubit_depth, alpha_two_qubit_count, beta_two_qubit_count, subexperiments])
        else:

            cursor.execute("""INSERT INTO Job (job, molecule, shots, layers, distributed, device, active_space_lower, active_space_upper, 
                            depth, qubit_count, two_qubit_depth, optimization_level, layout, two_qubit_count, date_run) 
                            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);""", 
                            [job, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, layout, two_qubit_count, datetime])

        cursor.close()        
        return True
        # except Exception as e: 
        #     print(e)
        #     return False
        # finally:
        #     cursor.close()


    def writeresultprocessed(self, job: str | dict, iterations: int, batches: int, samples_per_batch: int, max_davidson_cycles: int, subspace_dimension: int = None):
        try:
            cursor = self.connection.cursor()

            if type(iterations) != int or type(batches) != int or type(samples_per_batch) != int or type(max_davidson_cycles) != int:
                print("Incorrect type for integer input.")
                return False
            if not self._checkvalidjob(job, cursor):
                return False
            
            tempjob = job
            if type(job) == dict:
                tempjob = job[0]
            
            pid = str(hex(hash(time.time()))).upper()

            cursor.execute("INSERT INTO ProcessedResult VALUES (?, ?, ?, ?, ?, ?, ?);",
                            [pid, tempjob, iterations, batches, samples_per_batch, max_davidson_cycles, subspace_dimension])
            return pid
        
        except Exception as e: 
            print(e)
            return False
        finally:
            cursor.close()

    def _loadschema(self):
        try:
            # Read the schema file
            with open('schema.ddl', 'r') as f:
                schema_sql = f.read()

            # Connect to the SQLite database (this creates the file if it doesn't exist)
            conn = self.connection
            conn.execute("PRAGMA foreign_keys = ON;")
            conn.executescript(schema_sql)
            return True
        except Exception as e:
            print(e)
            return False

    def getmoleculeinfo(self, molecule: str):
        try:
            cursor = self.connection.cursor()
            
            cursor.execute("""SELECT job, distributed FROM Job, MoleculeBasis WHERE molecule = mid and name = ?;""", [molecule])
            jobs = cursor.fetchall()
            if len(jobs) == 0:
                print("No jobs found for this molecule.")
                return
            
            results = []

            for job, distributed in jobs:
                if bool(distributed) == True:
                    cursor.execute("""SELECT job1 FROM DistributedJob WHERE job0 = job;""", [job])
                    results.append(self.getjobinfo({0: job, 1: cursor.fetchone()[0]}))
                else:
                    results.append(self.getjobinfo(job))
            return results
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()

    def getjobinfofull(self, job: str | dict):
        try:
            cursor = self.connection.cursor()
            info = {}
            if type(job) == dict:
                # Distributed
                job0 = job[0]
                job1 = job[1]

                cursor.execute("""SELECT molecule, shots, layers, device, active_space_lower, active_space_upper, depth, 
                               qubit_count, two_qubit_depth, optimization_level, layout, overhead, cuts
                               FROM Job, DistributedJob WHERE job = ? and job0 = ? and job1 = ?;""", [job0, job0, job1])
                
                result = cursor.fetchone()
                if result is None:
                    print("Jobs not found in database.")
                    return False

                info['jobinfo'] = {
                    'molecule': result[0],
                    'shots': result[1],
                    'layers': result[2],
                    'device': result[3],
                    'active_space_lower': result[4],
                    'active_space_upper': result[5],
                    'depth': result[6],
                    'qubit_count': result[7],
                    'two_qubit_depth': result[8],
                    'optimization_level': result[9],
                    'layout': result[10],
                    'overhead': result[11],
                    'cuts': result[12],
                    'distributed' : True
                }

                cursor.execute("""SELECT pid, iterations, batches, samples_per_batch, max_davidson_cycles
                FROM ProcessedResult WHERE job = ?;""", [job0])

                result = cursor.fetchall()
                results = []
                if len(result) > 0:
                    for item in result:
                        results.append({
                            'pid': result[0],
                            'iterations': result[1],
                            'batches': result[2],
                            'samples_per_batch': result[3],
                            'max_davidson_cycles': result[4]
                        })
                info['results'] = results
            else:
                cursor.execute("""SELECT molecule, shots, layers, device, active_space_lower, active_space_upper, depth, 
                               qubit_count, two_qubit_depth, optimization_level, layout, distributed
                               FROM Job WHERE job = ?;""", [job])
                
                result = cursor.fetchone()
                if result is None:
                    print("Job not found in database.")
                    return False

                info['jobinfo'] = {
                    'molecule': result[0],
                    'shots': result[1],
                    'layers': result[2],
                    'device': result[3],
                    'active_space_lower': result[4],
                    'active_space_upper': result[5],
                    'depth': result[6],
                    'qubit_count': result[7],
                    'two_qubit_depth': result[8],
                    'optimization_level': result[9],
                    'layout': result[10],
                    'distributed' : result[11]
                }

                cursor.execute("""SELECT pid, iterations, batches, samples_per_batch, max_davidson_cycles
                FROM ProcessedResult WHERE job = ?;""", [job])

                result = cursor.fetchall()
                results = []
                if len(result) > 0:
                    for item in result:
                        results.append({
                            'pid': result[0],
                            'iterations': result[1],
                            'batches': result[2],
                            'samples_per_batch': result[3],
                            'max_davidson_cycles': result[4]
                        })
                info['results'] = results
            return info
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()

    def getjobinfo(self, job: str):
        try:
            cursor = self.connection.cursor()
            info = {}
            cursor.execute("""SELECT molecule, shots, layers, device, active_space_lower, active_space_upper, depth, 
                qubit_count, two_qubit_depth, optimization_level, layout, distributed, basis
                FROM Job, MoleculeBasis WHERE job = ? and molecule = mid;""", [job])
            
            result = cursor.fetchone()
            if result is None:
                print("Job not found in database.")
                return False

            info = {
                'molecule': result[0],
                'basis': result[12],
                'shots': result[1],
                'layers': result[2],
                'device': result[3],
                'active_space_lower': result[4],
                'active_space_upper': result[5],
                'depth': result[6],
                'qubit_count': result[7],
                'two_qubit_depth': result[8],
                'optimization_level': result[9],
                'layout': result[10],
                'distributed' : result[11]
            }
            

            if info['distributed']:
                cursor.execute("""SELECT job1, overhead, cuts, lowest_cost, alpha_depth, beta_depth, alpha_qubit_count, 
                               beta_qubit_count, alpha_two_qubit_depth, beta_two_qubit_depth
                               FROM DistributedJob WHERE job0 = ?;""", [job])
                
                result = cursor.fetchone()
                if result is None:
                    print("Job incorrectly saved; distributed tag true with no associated job in DistributedJob table.")
                    return False
                
                info['job0'] = job
                info['job1'] = result[0]
                info['overhead'] = result[1]
                info['cuts'] = result[2]
                info['lowest_cost'] = result[3]
                info['alpha_depth'] = result[4]
                info['beta_depth'] = result[5]
                info['alpha_qubit_count'] = result[6]
                info['beta_qubit_count'] = result[7]
                info['alpha_two_qubit_depth'] = result[8]
                info['beta_two_qubit_depth'] = result[9]
            return info
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()

    def initialize(self, dbname: str):
        try:
            # Open connection
            self.connect(dbname)
            cursor = self.connection.cursor()

            # Load schema
            self._loadschema()

            # Load hydrogen chains
            for i in list(range(2, 51, 8)) + [14, 16]:
                if not self.writemolecule(f'H{i}', 'h2n_parameters.xlsx'):
                    print(f"Molecule H{i} not written correctly")
                    pass
                self.writebasis(f'H{i}', 'STO-3G')
                self.writebasis(f'H{i}', 'cc-pVDZ')
                self.writebasis(f'H{i}', 'cc-pVTZ')
                self.writebasis(f'H{i}', 'cc-pVQZ')

            # Load in diatomics
            diatomics = ['BB', 'BBe', 'BC', 'BF', 'BH', 'BLi', 'BN', 'BO', 'BeBe', 'BeC', 'BeF', 'BeH', 'BeLi', 'BeN', 'BeO', 'CC', 'CF', 
                         'CH', 'CLi', 'CN', 'CO', 'FF', 'FH', 'FLi', 'FN', 'FO', 'HLi', 'HN', 'HO', 'LiLi', 'LiN', 'LiO', 'NN', 'NO', 'OO']
            
            for molec in diatomics:
                self.writemolecule(molec, 'updated_diatomics_parameters.xlsx')
                self.writebasis(molec, 'STO-3G')
                self.writebasis(molec, 'cc-pVDZ')
                self.writebasis(molec, 'cc-pVTZ')
                self.writebasis(molec, 'cc-pVQZ')

            # Load in n-acenes
            n_acenes = ['anthracene', 'decacene', 'dodecacene', 'heptacene', 'hexacene', 'naphthalene', 'nonacene', 'octacene', 'pentacene', 'tetracene', 'undecacene']
            for molec in n_acenes:
                self.writemolecule(molec, 'nacenes_parameters.xlsx')
                self.writebasis(molec, 'STO-3G')
                self.writebasis(molec, 'cc-pVDZ')
                self.writebasis(molec, 'cc-pVTZ')
                self.writebasis(molec, 'cc-pVQZ')

            self.writemolecule('benzene', 'misc_parameters.xlsx')
            self.writebasis('benzene', '6-31G*')
            self.writebasis('benzene', 'cc-pVDZ')
            self.writebasis('benzene', 'cc-pVTZ')
            cursor.execute("INSERT INTO MoleculeBasis (name, basis, entry) VALUES ('benzene', 'STO-6G', 2);")

            self.commit()
            return True
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()

    def addjobtimes(self, channel='ibm_quantum',
                 instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
        try:
            cursor = self.connection.cursor()
            cursor.execute("SELECT job FROM Job WHERE device <> 'Fake';")
            jobs = cursor.fetchall()
            service = QiskitRuntimeService(
                channel=channel,
                instance=instance)
            jobsnotfound = []
            for jobid in jobs:
                try: 
                    jobid = jobid[0]
                    job = service.job(jobid)
                    cursor.execute("UPDATE Job SET date_run = ? WHERE job = ?;", [job.creation_date, jobid])
                except RuntimeJobNotFound as r:
                    jobsnotfound.append(jobid)
                    print(r)
                    print(f"Skipping job {jobid}")
            return jobsnotfound
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()
    
    def addnote(self, job, note):
        try:
            cursor = self.connection.cursor()
            cursor.execute("UPDATE Job SET notes = ? WHERE job = ?;", [note, job])
            return True
        except Exception as e:
            print(e)
            self.connection.rollback()
            return False
        finally:
            cursor.close()

    def updatetables1(self, channel='ibm_quantum',
                 instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
        '''
        UPDATES TO SCHEMA/DATA SINCE IBM MEETING ON 6.4.2025
        Update gatecounts to correct value.
        Add two qubit gate count to table.
        Add benzene in new basis sets.
        Add the date/time that each job was sent.
        '''
        try: 
            cursor = self.connection.cursor()
            cursor.execute("ALTER TABLE Job ADD two_qubit_count INT;")
            cursor.execute("ALTER TABLE DistributedJob ADD alpha_two_qubit_count INT;")
            cursor.execute("ALTER TABLE DistributedJob ADD beta_two_qubit_count INT;")
            cursor.execute("ALTER TABLE Job ADD date_run DATETIME;")

            cursor.execute("SELECT job0 FROM DistributedJob;")
            jobs = cursor.fetchall()
            for job in jobs:
                with open(f'results/LO/metadata/{job[0]}_meta.json', "r") as file:
                    data = json.load(file)
                cursor.execute("UPDATE DistributedJob SET cuts = ? WHERE job0 = ?;", [len(data['circuit_params']['cuts']), job[0]])
            cursor.close()

            
            if not self.writebasis('benzene', 'cc-pVDZ') or not self.writebasis('benzene', 'cc-pVTZ'):
                return False
            self.commit()

            if not self.addjobtimes(channel, instance):
                print("Issue updating jobs. All other operations successfully commited. Try running .addjobtimes() again.")
                return False
            self.commit()

            if not self.updatetables2(channel, instance):
                print("Issue updating jobs. All other operations successfully commited. Try running .addjobtimes() again.")
                return False
            return True
        except Exception as e:
            print(e)
            cursor.close()
            self.connection.rollback()
            return False

    def updatedepth(self, channel, instance, verbose=True):
        try:
            cursor = self.connection.cursor()

            service = QiskitRuntimeService(
                channel='ibm_quantum',
                instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac')

            # Update single QPU jobs
            cursor.execute("SELECT job FROM Job WHERE distributed=0;")
            res = cursor.fetchall()
            
            for i, item in enumerate(res):
                if verbose:
                    print(f"{i} OUT OF {len(res)} (single qpu)")
                job = service.job(item[0])

                circuit = job.inputs['pubs'][0][0]
                two_qubit_depth = circuit.depth(lambda instr: len(instr.qubits)==2)
                two_qubit_count = circuit.num_nonlocal_gates()
                depth = circuit.depth() 

                # Update SQL database
                cursor.execute("UPDATE Job SET two_qubit_depth=?, two_qubit_count=?, depth=? WHERE job=?;", 
                            [two_qubit_depth, two_qubit_count, depth, item[0]])
                
                # Update json file
                with open(f"results/metadata/{item[0]}_meta.json", "r") as f:
                    params = json.load(f)
                
                if params['circuit_params']['depth'] == depth and params['circuit_params']['two_qubit_depth'] == two_qubit_depth and params['circuit_params']['two_qubit_count'] == two_qubit_count:
                    print("File already changed")
                else:
                    params['circuit_params']['depth'] = depth
                    params['circuit_params']['two_qubit_depth'] = two_qubit_depth
                    params['circuit_params']['two_qubit_count'] = two_qubit_count

                with open(f"results/metadata/{item[0]}_meta.json", "w") as f:
                    json.dump(params, f)

            # Update distributed jobs
            cursor.execute("SELECT job0, job1 FROM DistributedJob;")
            res = cursor.fetchall()
            skipped = []
            for i, item in enumerate(res):
                if verbose:
                    print(f"{i} OUT OF {len(res)} (distributed)")
                job0 = service.job(item[0])
                circuit0 = job0.inputs['pubs'][0][0]
                two_qubit_depth_alpha = circuit0.depth(lambda instr: len(instr.qubits)==2)
                two_qubit_count_alpha = circuit0.num_nonlocal_gates()
                depth_alpha = circuit0.depth() 

                job1 = service.job(item[1])
                circuit1 = job1.inputs['pubs'][0][0]
                two_qubit_depth_beta = circuit1.depth(lambda instr: len(instr.qubits)==2)
                two_qubit_count_beta = circuit1.num_nonlocal_gates()
                depth_beta = circuit1.depth() 

                depth = max(depth_alpha, depth_beta)
                two_qubit_count = two_qubit_count_alpha + two_qubit_count_beta
                two_qubit_depth = max(two_qubit_depth_alpha, two_qubit_depth_beta)

                # Update SQL database
                cursor.execute("UPDATE Job SET two_qubit_depth=?, two_qubit_count=?, depth=? WHERE job=?;", 
                               [two_qubit_depth, two_qubit_count, depth, item[0]])
                cursor.execute("""UPDATE DistributedJob SET alpha_two_qubit_depth=?, beta_two_qubit_depth=?, 
                               alpha_two_qubit_count=?, beta_two_qubit_count=?, alpha_depth=?, beta_depth=? WHERE job0=?;""", 
                               [two_qubit_depth_alpha, two_qubit_depth_beta, two_qubit_count_alpha, two_qubit_count_beta, depth_alpha, depth_beta, item[0]])
                try:
                    # Update json file
                    with open(f"results/metadata/{item[0]}_meta.json", "r") as f:
                        params = json.load(f)
                    
                    cuts = params['circuit_params']['cuts']

                    cursor.execute("UPDATE DistributedJob SET cuts = ? WHERE job =?;", [len(cuts), item[0]])

                    if params['circuit_params']['depth'] == depth and params['circuit_params']['two_qubit_depth'] == two_qubit_depth and params['circuit_params']['two_qubit_count'] == two_qubit_count and params['circuit_params']['two_qubit_count_alpha'] == two_qubit_count_alpha and params['circuit_params']['two_qubit_count_beta'] == two_qubit_count_beta:
                        print("File already updated")
                    else:
                        params['circuit_params']['depth'] = depth
                        params['circuit_params']['two_qubit_depth'] = two_qubit_depth
                        params['circuit_params']['two_qubit_count'] = two_qubit_count
                        params['circuit_params']['two_qubit_count_alpha'] = two_qubit_count_alpha
                        params['circuit_params']['two_qubit_count_beta'] = two_qubit_count_beta

                        with open(f"results/metadata/{item[0]}_meta.json", "w") as f:
                            json.dump(params, f)
                except Exception as e:
                    print(e)
                    skipped.append(item)

            cursor.close()
            self.commit()
            return skipped
        except Exception as e:
            print(e)
            cursor.close()
            self.connection.rollback()
            return False

    def updatetables2(self, channel='ibm_quantum',
                 instance='pinq-quebec-hub/univ-toronto/pr-hans-arno-jac'):
        try:
            cursor = self.connection.cursor()
            cursor.execute("ALTER TABLE Job ADD notes VARCHAR(400);")

            cursor.close()
            self.commit()

            if not self.updatedepth(channel, instance):
                print("Issue updating transpiled parameters. All other operations successfully commited. Try running .updatedepth() again.")
                return False
            return True
        except Exception as e:
            print(e)
            cursor.close()
            self.connection.rollback()
            return False

    def updatetables3(self):
        try:
            cursor = self.connection.cursor()
            # cursor.execute("ALTER TABLE DistributedJob ADD subexperiments INT;")
            self.commit()
            cursor.execute("SELECT job0 FROM DistributedJob;")
            jobs = cursor.fetchall()
            skipped = []
            for i, job in enumerate(jobs):
                print(f"UPDATING JOB {i} OUT OF {len(jobs)}")
                try:
                    with open(f'results/metadata/{job[0]}_meta.json') as f:
                        coeffs = json.load(f)['circuit_params']['coefficients']
                        cursor.execute("UPDATE DistributedJob SET subexperiments = ? WHERE job0 = ?;", [len(coeffs), job[0]])
                except Exception as e:
                    print(e)
                    skipped.append(job[0])
            self.commit()
            cursor.execute("ALTER TABLE ProcessedResult ADD subspace_dimension INT;")
            self.commit()
            return skipped
        except Exception as e:
            print(e)
            cursor.close()
            self.connection.rollback()
            return False

    def mergedatabases(self, dbnames: list[str], merged: str):
        '''
        Merge all of the databases in <dbnames> into the file <merged>
        Key priority will be given to the first item in <dbnames> (index 0)
        
        Precondition: No duplicate jobids across databases (jobid is unique).
                        <merged> is not one of the filenames in <dbnames>

        Primary key conflicts will be resolved in all tables except for Job and DistributedJob.
        '''
        # self.commit()?

        self.disconnect()

        if len(dbnames) < 1:
            print("Empty list given for dbnames.")
            return False

        # Copy over first database
        if os.path.isfile(merged):
            print(f"File {merged} already exists. Aborting to prevent rewriting. Please delete {merged} and try again if you wish to overwrite.")
            return False
        shutil.copy(dbnames[0], merged)

        if len(dbnames) < 2:
            print("Not enough databases to merge. Returning without making changes.")
            return True
        
        # Connect to new database
        if not self.connect(merged):
            print(f"Could not connect to database {merged}")
            return False
        try:
            cursor = self.connection.cursor()

            # Copy data from each database over
            for dbname in dbnames[1:]:
                print(f"Checking through database {dbname}")
                try:
                    if not os.path.isfile(dbname):
                        print(f"File {dbname} not found. Skipping in merge.")
                        continue
                    
                    # Get all values from current database
                    print(f"Getting all values")
                    tempcursor = sql.connect(dbname).cursor()

                    tempcursor.execute("SELECT * FROM ProcessedResult;")
                    processed = [list(item) for item in tempcursor.fetchall()]

                    tempcursor.execute("SELECT * FROM DistributedJob;")
                    distributed = [list(item) for item in tempcursor.fetchall()]

                    tempcursor.execute("SELECT * FROM Job;")
                    jobs = [list(item) for item in tempcursor.fetchall()]
                    jobchecks = copy.deepcopy(jobs)

                    tempcursor.execute("SELECT * FROM MoleculeBasis;")
                    basis = [list(item) for item in tempcursor.fetchall()]

                    tempcursor.execute("SELECT * FROM Molecule;")
                    molecule = [list(item) for item in tempcursor.fetchall()]

                    for mol in molecule:
                        print(f"Checking molecule {mol[0]}")
                        cursor.execute("SELECT * FROM Molecule WHERE name = ?;", [mol[0]])
                        duplicatemol = cursor.fetchone()
                        if duplicatemol is not None and list(duplicatemol) != mol:
                            print(f"Conflicting files for molecule {mol[0]}: {mol[1]} and {duplicatemol[1]}. Aborting.")
                            os.remove(merged)
                            return False
                        if duplicatemol is None:
                            print("Inserting molecule")
                            cursor.execute("INSERT INTO Molecule VALUES (?, ?);", [m for m in mol])
                    
                    for base in basis:
                        # base[0]: molecule id (unique)
                        # base[1]: molecule name
                        # base[2]: basis set
                        # base[3]: entry
                        print(f"Checking {base[1]} in {base[2]} basis")
                        cursor.execute("SELECT * FROM MoleculeBasis WHERE name = ? and basis = ?;", [base[1], base[2]])
                        duplicatebase = cursor.fetchone()
                        print("GMJ HERE: ",duplicatebase)
                        if duplicatebase is not None and list(duplicatebase) != base:
                            if duplicatebase[3] == base[3]:
                                print(f"Molecule {base[1]} in {base[2]} basis has conflicting primary keys; switching {base[0]} to {duplicatebase[0]}")
                                # Same MoleculeBasis entry, different primary keys
                                for job in jobchecks:
                                    if job[1] == base[0]:
                                        print(f"Changing job {job[0]}'s mid from {job[1]} to {duplicatebase[0]}")
                                        fixjob = jobs.index(job)
                                        jobs[fixjob][1] = duplicatebase[0]
                                base[0] = duplicatebase[0]
                            else:
                                print(f"Conflicting values for {base[1]} in the {base[2]} basis; given entries {base[3]} and {duplicatebase[3]}")
                                os.remove(merged)
                                return False
                        elif duplicatebase is None:
                            # Molecule basis not in database yet
                            cursor.execute("SELECT * FROM MoleculeBasis WHERE mid = ?;", [base[0]])
                            duplicatebase = cursor.fetchone()
                            print("GMJ 2 HERE: ", duplicatebase)
                            if duplicatebase is not None:
                                # Conflicting mids
                                cursor.execute("SELECT max(mid) FROM MoleculeBasis;")
                                newmid = cursor.fetchone()
                                if newmid is None:
                                    print(f"Error finding new mid from MoleculeBasis")
                                    os.remove(merged)
                                    return False
                                
                                for job in jobchecks:
                                    if job[1] == base[0]:
                                        print(f"Changing job {job[0]}'s mid from {job[1]} to {newmid + 1}")
                                        fixjob = jobs.index(job)
                                        jobs[fixjob][1] = newmid + 1
                                base[0] = newmid + 1
                        if duplicatebase is None or list(duplicatebase) != base:
                            print("Inserting into db")
                            cursor.execute("INSERT INTO MoleculeBasis VALUES (?, ?, ?, ?);", [b for b in base])

                    for job in jobs:
                        print(f"Checking job {job}")
                        cursor.execute("SELECT * FROM Job WHERE job = ?;", [job[0]])
                        duplicatejob = cursor.fetchone()
                        if duplicatejob is not None:
                            duplicatejob = list(duplicatejob)
                            if job != duplicatejob:
                                # cursor.execute("SELECT name, basis FROM MoleculeBasis WHERE mid=?;", [duplicatejob[1]])
                                # tempmol = cursor.fetchone()
                                # realmol = ()
                                # for mol in basis:
                                #     if mol[0] == job[1]:
                                #         realmol = mol
                                # if realmol[1:] != list(tempmol):
                                print(f"Conflicting values for job {job[0]}. Aborting.")
                                os.remove(merged)
                                return False
                                # else: 
                                #     print(f"Mid for {job[0]} was changed from {job[1]} to {duplicatejob[1]}")
                        else:
                            print(f"Inserting job {job[0]} into db")
                            cursor.execute("""INSERT INTO Job (job, molecule, shots, layers, distributed, device, active_space_lower, active_space_upper, 
                                           depth, qubit_count, two_qubit_depth, optimization_level, layout, two_qubit_count, date_run, notes) 
                                           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);""", [j for j in job])

                    for dist in distributed:
                        print(f"Checking distributed job {dist[0]}, {dist[1]}")
                        cursor.execute("SELECT * FROM DistributedJob WHERE job0 = ?;", [dist[0]])
                        duplicatejob = cursor.fetchone()
                        if duplicatejob is not None:
                            if dist != list(duplicatejob):
                                print(f"Conflicting values for job {dist[0]}, {dist[1]}. Aborting.")
                                os.remove(merged)
                                return False
                        else:
                            print(f"Inserting distributed job {dist[0]} into db")
                            cursor.execute("INSERT INTO DistributedJob VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", [d for d in dist])

                    for result in processed:
                        print(f"Checking result {result[0]}")
                        cursor.execute("SELECT * FROM ProcessedResult WHERE pid = ?;", [result[0]])
                        duplicateresult = cursor.fetchone()
                        if duplicateresult is not None:
                            duplicateresult = list(duplicateresult)
                            if list(duplicateresult) != result:
                                print(f"Duplicate keys found for result {result[0]}. Aborting to avoid file parsing issues.")
                                return False
                                # result[0] = hex(hash(time.time()))
                        if duplicateresult != result:
                            print("Inserting result")
                            cursor.execute("INSERT INTO ProcessedResult VALUES (?, ?, ?, ?, ?, ?, ?);", [r for r in result])
                
                except Exception as e:
                    print("Exception when running temporary cursor")
                    print(e)
                    os.remove(merged)
                    return False
                finally:
                    tempcursor.close()
            self.commit()
            return True
        except Exception as e:
            print("Exception found outside of dbnames loop")
            print(e)
            os.remove(merged)
            return False
        finally:
            cursor.close()