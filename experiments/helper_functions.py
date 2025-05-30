#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 30 14:13:24 2025

@author: Aditya K. Rao
@github: @adirao-projects
"""

import json
import datetime

import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import gridspec

from itertools import product

from qiskit_ibm_runtime import QiskitRuntimeService

from generallucj import LUCJ
from sql_methods import Write_SQL

def populate_sql():
    db = Write_SQL()
    db.connect('akr.db')
    
    db.writemolecule('Benzene', 'misc_parameters.xlsx')
    db.writebasis('Benzene', 'STO-6G')
    
    db.commit()
    db.disconnect()
    
    

def setup_job(molecule, basis, layers=1, shots=1000, distributed=False):
    db = Write_SQL()
    db.connect('akr.db')
    
    molocule_parameters = db.readbasis(molecule, basis)
    
    print(molocule_parameters)
    
    #lucj_job = LUCJ()
    
    return NotImplementedError


def send_job(jobid):
    # Save meta to sql database
    return NotImplementedError


def get_job(jobid):
    # save
    return NotImplementedError


def post_process():
    # save meta to sql database
    return NotImplementedError


def get_post_process():
    # read meta and data 
    return NotImplementedError


if __name__ == '__main__':
    populate_sql()
    #setup_job('benzene', 'STO-6G', layers=1, shots=10000, distributed=False)
