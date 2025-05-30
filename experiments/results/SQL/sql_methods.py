from typing import Optional
from datetime import date, datetime
import pandas as pd
import sqlite3 as sql
import csv

class Write_SQL:

    def __init__(self) -> None:
        """Initialize this VetClinic instance, with no database connection
        yet.
        """
        self.connection = None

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

    def writemolecule(self, name, file):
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
            if result == file:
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
    
    def readmolecule(self):
        try:
            cursor = self.connection.cursor()
            cursor.execute("SELECT * FROM Molecule;")
            return cursor.fetchall()
        except Exception as e: 
            print(e)
            return
        
    def readbasis(self):
        try:
            cursor = self.connection.cursor()
            cursor.execute("SELECT * FROM MoleculeBasis;")
            return cursor.fetchall()
        except Exception as e: 
            print(e)
            return

    def writebasis(self, name, basis):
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
            if len(ind) != 1:
                print("Something went wrong with row selection")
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
        
    def _gatecounthelper(self, job, gatecounts, cursor, index):
        '''
        Precondition: Job is a valid job id that exists in the database.
        '''

        if type(gatecounts) != dict:
            print(f"Gatecounts must be dict, not type {type(gatecounts)}")
            return False
        gates = gatecounts.keys()
        temp = {}
        defaults = ['rz', 'sx', 'ecr', 'x', 'measure', 'barrier']
        for item in defaults:
            if item not in gates:
                temp[item] = 0
            else:
                temp[item] = gatecounts[item]
            
        for item in gates:
            if item not in defaults:
                print(f"Gate {item} not part of gatecounts table. Consider changing schema?")
                print(f"Recommend storing this information elsewhere: Circuit has {gatecounts[item]} {item} gates")

        cursor.execute("INSERT INTO GateCounts VALUES (?, ?, ?, ?, ?, ?, ?, ?);", 
                       [job, index, temp['rz'], temp['sx'], temp['ecr'], temp['x'], temp['measure'], temp['barrier']])

    def _checkvalidjob(self, job, cursor):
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


    def writegatecounts(self, job, gatecounts):
        if type(job) != str and type(job) != dict:
            print("Invalid job format. Must be dict or str.")
            return False
        
        try: 
            cursor = self.connection.cursor()
            if not self._checkvalidjob(job, cursor):
                return False
            
            if type(job) == dict:
                for i in range(len(gatecounts)):
                    if not self._gatecounthelper(job[0], gatecounts[i], cursor, i):
                        return False
            else:
                if not self._gatecounthelper(job, gatecounts, cursor, 0):
                    return False
            return True
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()

    def writejob(self, molecule, basis, shots, layers, job, distributed, active_space, device='real', overhead=None, 
                 coefficients=None, depth=None, qubit_count=None, two_qubit_depth=None, optimization_level=None, resilliance_level=None, layout=None, cuts=None, gatecounts=None):
        try:
            cursor = self.connection.cursor()

            if type(active_space) != list:
                print(f"Invalid active space type: expected list, got {type(active_space)}")
                return False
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
            if type(shots) != int or type(layers) != int or type(distributed) != bool:
                print("Incorrect parmeter types.")
                return False
            if distributed:
                if type(job) != dict:
                    print("Invalid job format for distributed: Requires dictionary with keys 0 and 1.")
                    return False
                if overhead is not None and type(overhead) != float:
                    print(f"Incorrect type for overhead. Must be float, not {type(overhead)}")
                    return False
                if coefficients is not None and type(coefficients) != str:
                    print(f"Incorrect type for coefficients. Must be a file name (string), not {type(coefficients)}")
                    return False
                job0 = job[0]
                job1 = job[1]
                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", 
                               [job0, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, resilliance_level, layout])
                cursor.execute("INSERT INTO DistributedJob VALUES (?, ?, ?, ?, ?);", [job0, job1, overhead, coefficients, cuts])
            else:
                if type(job) != str:
                    print(f"Invalid type for job. Distributed: {distributed} Job: {type(job)}")
                    return False
                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", 
                               [job, mid[0], shots, layers, distributed, device, active_start, active_stop, depth, qubit_count, two_qubit_depth, optimization_level, resilliance_level, layout])
            
            if gatecounts is not None:
                print("Writing gate counts")
                return self.writegatecounts(job, gatecounts)
            return True
        except Exception as e: 
            print(e)
            return False
        finally:
            cursor.close()


    def writeresultraw(self, job, counts):
        try:
            cursor = self.connection.cursor()
            if type(counts) != str:
                print(f"Incorrect type for counts. Must be a file name (string), not {type(counts)}")
                return False
            
            if not self._checkvalidjob(job, cursor):
                return False

            if type(job) == dict:
                cursor.execute("INSERT INTO Result VALUES (?, ?);", [job[0], counts])
            else:
                cursor.execute("INSERT INTO Result VALUES (?, ?);", [job, counts])

            return True
        except Exception as e: 
            print(e)
            return False
        finally:
            cursor.close()

    def writeresultprocessed(self, job, iterations, batches, samples_per_batch, max_davidson_cycles, e_hist, s_hist, occupancy_hist):
        try:
            cursor = self.connection.cursor()

            if type(iterations) != int or type(batches) != int or type(samples_per_batch) != int or type(max_davidson_cycles) != int:
                print("Incorrect type for integer input.")
                return False
            if type(e_hist) != str or type(s_hist) != str or type(occupancy_hist) != str:
                print("Incorrect type; files must be strings.")
                return False
            if not self._checkvalidjob(job, cursor):
                return False
            
            tempjob = job
            if type(job) == dict:
                tempjob = job[0]

            # TODO: Hash the time instead of using autoincrement
            cursor.execute("INSERT INTO Processed (job, iterations, batches, samples_per_batch, max_davidson_cycles, e_hist, s_hist, occupancy_hist) VALUES (?, ?, ?, ?, ?, ?, ?, ?);",
                            [tempjob, iterations, batches, samples_per_batch, max_davidson_cycles, e_hist, s_hist, occupancy_hist])
            return True
        except Exception as e: 
            print(e)
            return False
        finally:
            cursor.close()

    def _loadschema(self):
        try:
            # Read the schema file
            with open('results/SQL/schema.ddl', 'r') as f:
                schema_sql = f.read()

            # Connect to the SQLite database (this creates the file if it doesn't exist)
            conn = self.connection
            conn.execute("PRAGMA foreign_keys = ON;")
            conn.executescript(schema_sql)
            return True
        except Exception as e:
            print(e)
            return False
    
    def initialize(self, dbname):
        try:
            # Open connection
            self.connect(dbname)
            cursor = self.connection.cursor()

            # Load schema
            self._loadschema()

            # Load hydrogen chains
            for i in range(2, 51, 8):
                self.writemolecule(f'H{i}', 'h2n_parameters.xlsx')
                self.writebasis(f'H{i}', 'STO-3G')
                self.writebasis(f'H{i}', 'cc-pVDZ')
                self.writebasis(f'H{i}', 'cc-pVTZ')
                self.writebasis(f'H{i}', 'cc-pVQZ')

            # Load in diatomics
            diatomics = ['BB', 'BBe', 'BC', 'BF', 'BH', 'BLi', 'BN', 'BO', 'BeBe', 'BeC', 'BeF', 'BeH', 'BeLi', 'BeN', 'BeO', 
                         'CC', 'CF', 'CH', 'CLi', 'CN', 'CO', 'FF', 'FH', 'FLi', 'FN', 'FO', 'HH', 'HLi', 'HN', 'HO', 'LiLi', 'LiN', 'LiO', 'NN', 'NO', 'OO']
            
            for molec in diatomics:
                self.writemolecule(molec, 'updated_diatomics_parameters.xlsx')
                self.writebasis(molec, 'STO-3G')
                self.writebasis(molec, 'cc-pVDZ')
                self.writebasis(molec, 'cc-pVTZ')
                self.writebasis(molec, 'cc-pVQZ')

            # TODO: Load in n-acenes

            # Load in misc (benzene)


            print(self.readmolecule())
            print(self.readbasis())
            self.commit()
            pass
        except Exception as e:
            print(e)
            return False
        finally:
            cursor.close()
            self.disconnect()
