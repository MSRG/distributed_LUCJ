# -*- coding: utf-8 -*-
"""
Created on Sun May 17 10:59:17 2020
Updated on Wed May 28 11:10:09 2025



@author: Aditya K. Rao
@author: Jenny R. Moore
"""

import sqlite3
#from pysqlcipher3 import dbapi2 as sqlite3 #Copied from stackoverflow https://stackoverflow.com/questions/50381616/how-to-connect-to-a-protected-sqlite3-database-with-python
import pandas as pd
# import os
"""import argparse

parser = argparse.ArgumentParser(description="Database Functions in one program")
parser.add_argument("-q","--quit",help="quits program")
parser.add_argument("-i","--insert", help="insert using SQL query")
parser.add_argument("-iwp","--insertwithprompt", help="insert using a prompt")
parser.add_argument("-r","--read", help="read using SQL query")
parser.add_argument("-rwp","--readwithprompt", help="read using a prompt")
parser.add_argument("-db2df","--database2dataframe", help="Converts database to pandas dataframe")
args = parser.parse_args()
"""

class DatabaseHelper:
    def __init__(self, path, database, password=""):
        self.path=path
        self.__password=password
        self.database=database
    
    def __open_db(self): #Private Function
        full_path = self.path+"/"+self.database
        
        db_ = sqlite3.connect(full_path)
        db = db_.cursor()
        db.execute('''CREATE TABLE IF NOT EXISTS jobs 
                       (job_id INTEGER PRIMARY KEY, username TEXT NOT NULL, password_hash TEXT NOT NULL, salt TEXT NOT NULL)
                       ''')
         
        db.execute('''CREATE TABLE IF NOT EXISTS results
                        (result_id INTEGER PRIMARY KEY, name TEXT NOT NULL, advisor_id INT NOT NULL, csv TEXT NOT NULL)''')
                                
        return db, db_
    
        db.close()

    def db_insert(self,query="", parameters=""):
        db, db_conn = self.__open_db()
        
        if query=="":
            query = str(input())
        
        try:
            if parameters=="":
                db.execute(query)
            else:
                db.execute(query, parameters)
        except Exception as e:
            print("BAD SQL")
            print(e)
            pass
        db_conn.commit()
        db_conn.close()
        
    def db_sql(self,query="", parameters=""):
        db, db_conn = self.__open_db()
        
        if query=="":
            query = str(input())
        
        try:
            if parameters=="":
                db.execute(query)
            else:
                db.execute(query, parameters)
        except Exception as e:
            print("BAD SQL")
            print(e)
            pass
        db_conn.commit()
        db_conn.close()

    
    def db_read(self,query="", parameters=""):
        db, db_conn = self.__open_db()
        

        try:
            if parameters=="":
                db.execute(query)
            else:
                db.execute(query, parameters)
            return db.fetchall()    
           
        except Exception as e:
            print("BAD SQL QUERY")
            print(e)
            print("Continue Code")
            pass
        
        print("HERE")
        db.close()

    def db_read_df(self,query="", parameters=""):
        db, db_ = self.__open_db()
        

        try:
            df = pd.read_sql_query(query, db_)
            print(df)
            return df
        except Exception as e:
            print("BAD SQL QUERY")
            print(e)
            print("Continue Code")
            pass
        
    def db_to_df(self):
        db, db_ = self.__open_db()
        
        df = pd.read_sql_query("SELECT * FROM "+self.database, db)
        #df.columns = stores.keys
        db.close()
        print(df)
        return df
        
if __name__ == "__main__":
    #DBMS = db_manip(os.getcwd(),"userdata.db")
    pass