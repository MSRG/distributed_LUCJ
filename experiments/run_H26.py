from helper_functions import ExperimentManager
from sql_methods import Write_SQL
from joblib import Parallel, delayed

if __name__ == '__main__':
    handler = ExperimentManager('jrm.db', backend_name='ibm_strasbourg')
    writer = Write_SQL()
    writer.connect('jrm.db')

    cursor = writer.connection.cursor()
    cursor.execute("SELECT job FROM (SELECT job.job, pid, molecule, layers FROM job FULL JOIN processedresult on job.job = processedresult.job WHERE pid IS NULL) AS p, moleculebasis where mid=molecule and name = 'H26';")
    res = cursor.fetchall()

    parameters =  {
        'iterations' : 10,   # Number of SQD iterations
        'batches' : 5,      # Number of batches
        'samples' : 20000,  # Number of samples per batch
        'davidson' : 200    # Maximum number of Davidson Cycles
    }

    out = Parallel(n_jobs=1)(delayed(handler.post_process)(item[0], parameters) for item in res)