#!/bin/bash
pip wheel . --no-deps -w /home/gjones/projects/def-jacobsen/gjones/wheels/
pip install --find-links=/home/gjones/projects/def-jacobsen/gjones/wheels/ distributed-lucj
