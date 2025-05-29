from typing import Optional
from datetime import date, datetime
import pandas as pd
import sqlite3 as sql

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
        except:
            return False

    def disconnect(self) -> bool:
        """Close this instance's connection to the database.

        Return True if closing the connection was successful, False otherwise.
        I.e., do NOT throw an error if closing the connection fails.
        """
        try:
            self.connection.close()
            return True
        except:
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
        except:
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
        except:
            print("Error")
            return
        
    def readbasis(self):
        try:
            cursor = self.connection.cursor()
            cursor.execute("SELECT * FROM MoleculeBasis;")
            return cursor.fetchall()
        except:
            print("Error")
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
            print(row.index)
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

    def writejob(self, molecule, basis, shots, layers, job, distributed, active_space, device='real', overhead=None, 
                 coefficients=None, depth=None, qubit_count=None, two_qubit_depth=None, optimization_level=None, resilliance_level=None, layout=None):
        try:
            cursor = self.connection.cursor()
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
                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?);", [job0, mid[0], shots, layers, distributed])
                cursor.execute("INSERT INTO DistributedJob VALUES (?, ?, ?, ?);", [job0, job1, overhead, coefficients])
            else:
                if type(job) != str:
                    return False
                cursor.execute("INSERT INTO Job VALUES (?, ?, ?, ?, ?, ?);", [job, mid[0], shots, layers, distributed])
            return True
        except:
            return False
        finally:
            cursor.close()

    def writeresultraw(self, job, counts):
        try:
            cursor = self.connection.cursor()
            if type(counts) != str:
                print(f"Incorrect type for counts. Must be a file name (string), not {type(counts)}")
                return False
            
            if type(job) == dict:
                job0 = job[0]
                job1 = job[1]

                cursor.execute("SELECT job1 FROM DistributedJob WHERE job0 = ?;", [job0])
                
                result = cursor.fetchone()
                if result is None or result[0] != job1:
                    print("Jobs not in database. Please insert using writejob.")
                    return False
                
                cursor.execute("INSERT INTO Result VALUES (?, ?);", [job0, counts])
            elif type(job) == str:
                cursor.execute("SELECT job1 FROM Job WHERE job = ?;", [job])
                
                result = cursor.fetchone()
                if result is None:
                    print("Jobs not in database. Please insert using writejob.")
                    return False

                cursor.execute("INSERT INTO Result VALUES (?, ?);", [job, counts])
            else:
                print(f"Incorrect job format: type {type(job)}")
                return False
            return True
        except:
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
            # TODO: Find jobs
        except:
            return False
        finally:
            pass
        pass