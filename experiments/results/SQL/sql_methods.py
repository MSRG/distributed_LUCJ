from typing import Optional
from datetime import date, datetime
import pandas as pd
import psycopg2 as pg
import psycopg2.extensions as pg_ext


class LUCJ_SQL:
    connection: Optional[pg_ext.connection]

    def __init__(self) -> None:
        """Initialize this VetClinic instance, with no database connection
        yet.
        """
        self.connection = None

    def connect(self, dbname: str, username: str, password: str) -> bool:
        """Establish a connection to the database <dbname> using the
        username <username> and password <password>, and assign it to the
        instance attribute <connection>. In addition, set the search path
        to LUCJ.

        Return True if the connection was made successfully, False otherwise.
        I.e., do NOT throw an error if making the connection fails.
        """
        try:
            self.connection = pg.connect(
                dbname=dbname, user=username, password=password,
                options="-c search_path=LUCJ"
            )
            self.connection.set_client_encoding("UTF8")
            return True
        except pg.Error:
            return False

    def disconnect(self) -> bool:
        """Close this instance's connection to the database.

        Return True if closing the connection was successful, False otherwise.
        I.e., do NOT throw an error if closing the connection fails.
        """
        try:
            if self.connection and not self.connection.closed:
                self.connection.close()
            return True
        except pg.Error:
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
            return False

        try:
            cursor = self.connection.cursor()
            cursor.execute("""SELECT file FROM Molecule WHERE name = %s;""", [name])
            result = cursor.fetcone()
            if result == file:
                return True

            if result is not None:
                return False

            cursor.execute("INSERT INTO Molecule VALUES (%s, %s);", [name, file])
            return True
        except:
            return False
        finally: cursor.close()

    def writebasis(self, name, basis):
        try:
            cursor = self.connection.cursor()
            cursor.execute("""SELECT file FROM Molecule WHERE name = %s;""", [name])
            file = cursor.fetcone()

            if file is None:
                print(f"Molecule {name} does not exist; please use writemolecule to provide correct file.")
                return False

            if file[file.find('.'):] != '.xlsx':
                print(f"File not excel file. Please update molecule {name} with excel file path.")
                return False

            df = pd.read_excel(file)
            molecule = df.loc[df['structure'].str[-5-len(name):-4] == f'/{name}']
            row = molecule.loc[molecule['basis'] == basis]
            ind = row.index
            if len(ind) != 1:
                return False

            cursor.execute("INSERT INTO MoleculeBasis VALUES (%s, %s, %s);", [name, basis, ind[0]])
            return True
        except:
            return False
        finally: cursor.close()


    def writejob(self, molecule, basis, shots, layers, job, distributed, overhead=None, coefficients=None):
        try:
            cursor = self.connection.cursor()
            cursor.execute("""SELECT mid FROM MoleculeBasis WHERE name = %s and basis = %s;""", [molecule, basis])
            mid = cursor.fetchone()
            if mid is None:
                result = self.writebasis(molecule, basis)
                if not result:
                    print("Could not find molecule in specified basis within the database. Please add it with writemolecule.")
                    return False
                cursor.execute("""SELECT mid FROM MoleculeBasis WHERE name = %s and basis = %s;""", [molecule, basis])
                mid = cursor.fetchone()
            if type(shots) != int or type(layers) != int or type(distributed) != bool:
                print("Incorrect parmeter types.")
                return False
            if distributed:
                cursor.execute("INSERT INTO Jobs VALUES (%s, %s, %s);", [name, basis, ind[0]])

                pass
            else:
                pass
            return True
        except:
            return False
        finally:
            cursor.close()
        # Check if molecule basis exists
        # Check if molecule exists

        -- A qiskit runtime job with id <job>, running the molecule <molecule> in its
        -- specified basis with <shots> shots and <layers> layers.
        -- If <distributed> is TRUE, job should be the job associated with index 0.
        CREATE TABLE Job (
            jid SERIAL PRIMARY KEY,
            molecule INT NOT NULL REFERENCES MoleculeBasis(mid),
            shots INT NOT NULL,
            layers INT NOT NULL,
            job VARCHAR(30) NOT NULL,
            distributed BOOLEAN NOT NULL
        );

        -- Extra information required for an LO circuit associated with job <jid>, including 
        -- the job associated with index 1 <job1>, the overhead <overhead>, and the path to the file 
        -- containing the probability coefficients for each circuit cut <coefficients>.
        CREATE TABLE DistributedJob (
            jid INT PRIMARY KEY REFERENCES Job(jid),
            job1 VARCHAR(30) NOT NULL,
            overhead FLOAT,
            coefficients VARCHAR(200)
        );

    def writeresultraw():

    def writeresultprocessed():