DROP SCHEMA IF EXISTS LUCJ CASCADE;
CREATE SCHEMA LUCJ;
SET SEARCH_PATH TO LUCJ;

-- A molecule <name> and the path to the file <file> containing its information
CREATE TABLE Molecule (
    name VARCHAR(200) PRIMARY KEY,
    file VARCHAR(200) UNIQUE
)

-- A molecule <name> in a chosen basis set <basis>, and the index <entry>
-- of the file noted in Molecule that contains its information.
CREATE TABLE MoleculeBasis (
    mid INT PRIMARY KEY AUTO_INCREMENT,
    name VARCHAR(200) NOT NULL REFERENCES Molecule(name),
    basis VARCHAR(10) NOT NULL,
    entry INT NOT NULL,
    UNIQUE (name, basis), 
    UNIQUE (name, entry)
)

-- A qiskit runtime job with id <job>, running the molecule <molecule> in its
-- specified basis with <shots> shots and <layers> layers.
-- If <distributed> is TRUE, job should be the job associated with index 0.
CREATE TABLE Job (
    jid INT PRIMARY KEY AUTO_INCREMENT,
    molecule INT NOT NULL REFERENCES MoleculeBasis(mid),
    shots INT NOT NULL,
    layers INT NOT NULL,
    job VARCHAR(30) NOT NULL,
    distributed BOOLEAN NOT NULL
)

-- Extra information required for an LO circuit associated with job <jid>, including 
-- the job associated with index 1 <job1>, the overhead <overhead>, and the path to the file 
-- containing the probability coefficients for each circuit cut <coefficients>.
CREATE TABLE DistributedJob (
    jid INT PRIMARY KEY REFERENCES Job(jid),
    job1 VARCHAR(30) NOT NULL,
    overhead FLOAT,
    coefficients VARCHAR(200)
)

-- The path to the file <counts> containing the unprocessed results for the job <job>.
CREATE TABLE Result (
    job PRIMARY KEY REFERENCES Job(jid),
    counts VARCHAR(200) NOT NULL, 
)

-- The paths to the files containing the results <e_hist>, <s_hist>, and <occupancy_hist>
-- from processing the results from the job <job> using <iterations> iterations, 
-- <samples_per_batch> samples per batch, and <max_davidson_cycles> max davidson cycles.
CREATE TABLE Processed (
    pid INT PRIMARY KEY AUTO_INCREMENT,
    job NOT NULL REFERENCES Result(job),
    iterations INT NOT NULL,
    batches INT NOT NULL,
    samples_per_batch INT NOT NULL,
    max_davidson_cycles INT NOT NULL,
    e_hist VARCHAR(200) NOT NULL, 
    s_hist VARCHAR(200) NOT NULL, 
    occupancy_hist VARCHAR(200) NOT NULL
)