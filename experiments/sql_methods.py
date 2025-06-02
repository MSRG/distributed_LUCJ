from datetime import date, datetime
import pandas as pd
import sqlite3 as sql
import time

class Write_SQL:

    def __init__(self) -> None:
        """Initialize this VetClinic instance, with no database connection
        yet.
        """
        self.connection = None

    def raw_sql_query(self, sql):
        try:
            cursor = self.connection.cursor()
            cursor.execute(sql)
            result = cursor.fetchone()
        
            return result
            
        except Exception as e:
            print(e)
            return False
        finally: cursor.close()

    def connect(self, dbname: str) -> bool:
        """Establish a connection to the database <dbname>, and assign it to the
        instance attribute <connection>. In addition, set the search path
        to LUCJ.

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
        '''
        
        '''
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
                 depth:int=None, qubit_count:int=None, two_qubit_depth:int=None, optimization_level:int=None, layout:str=None, cuts:int=None,
                 lowest_cost: bool=None, alpha_depth: int = None, beta_depth: int = None, alpha_qubit_count: int = None, beta_qubit_count: int = None, 
                 alpha_two_qubit_count: int = None, beta_two_qubit_count: int = None):
        try:
            cursor = self.connection.cursor()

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
                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", 
                               [job0, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, layout])
                cursor.execute("INSERT INTO DistributedJob VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", [job0, job1, overhead, cuts, lowest_cost, alpha_depth, beta_depth, 
                                                                                      alpha_qubit_count, beta_qubit_count, alpha_two_qubit_count, beta_two_qubit_count])
            else:

                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", 
                               [job, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, layout])
            
            return True
        except Exception as e: 
            print(e)
            return False
        finally:
            cursor.close()


    def writeresultprocessed(self, job: str | dict, iterations: int, batches: int, samples_per_batch: int, max_davidson_cycles: int):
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
            
            pid = time.time()
            cursor.execute("INSERT INTO ProcessedResult VALUES (?, ?, ?, ?, ?, ?);",
                            [pid, tempjob, iterations, batches, samples_per_batch, max_davidson_cycles])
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
            
            cursor.execute("""SELECT job, distributed FROM Job WHERE molecule = ?;""", [molecule])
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

    def getjobinfo(self, job: str | dict):
        try:
            cursor = self.connection.cursor()
            info = {}
            if type(job) == dict:
                # Distributed
                job0 = job[0]
                job1 = job[1]

                cursor.execute("""SELECT molecule, shots, layers, device, active_space_lower, active_space_upper, depth, 
                               qubit_count, two_qubit_depth, optimization_level, resillience_level, layout, overhead, cuts
                               FROM Job, DistributedJob WHERE job = ? and job0 = ? and job1 = ?;""", [job0, job1])
                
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
                    'resillience_level': result[10],
                    'layout': result[11],
                    'overhead': result[12],
                    'cuts': result[13],
                    'distributed' : True,
                }

                cursor.execute("""SELECT pid, iterations, batches, samples_per_cycle, max_davidson_cycles
                FROM ProcessedResult WHERE job = ?;""", [job0])

                result = cursor.fetchall()
                if len(result) > 0:
                    results = []
                    for item in result:
                        results.append({
                            'pid': result[0],
                            'iterations': result[1],
                            'batches': result[2],
                            'samples_per_cycle': result[3],
                            'max_davidson_cycles': result[4]
                        })
                    info['results'] = results
            else:
                cursor.execute("""SELECT molecule, shots, layers, device, active_space_lower, active_space_upper, depth, 
                               qubit_count, two_qubit_depth, optimization_level, resillience_level, layout, distributed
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
                    'resillience_level': result[10],
                    'layout': result[11],
                    'distributed' : result[12],
                }

                cursor.execute("""SELECT pid, iterations, batches, samples_per_cycle, max_davidson_cycles
                FROM ProcessedResult WHERE job = ?;""", [job])

                result = cursor.fetchall()
                if len(result) > 0:
                    results = []
                    for item in result:
                        results.append({
                            'pid': result[0],
                            'iterations': result[1],
                            'batches': result[2],
                            'samples_per_cycle': result[3],
                            'max_davidson_cycles': result[4]
                        })
                    info['results'] = results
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
            for i in range(2, 51, 8):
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

            # TODO: Load in n-acenes

            self.writemolecule('benzene', 'misc_parameters.xlsx')
            self.writebasis('benzene', '6-31G*')
            cursor.execute("INSERT INTO MoleculeBasis (name, basis, entry) VALUES ('benzene', 'STO-6G', 2);")

            self.commit()
            return True
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()
