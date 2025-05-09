#!/bin/bash
docker build -t deb . && docker run deb # Uncomment if you want to run it in command line: && docker run -it deb /bin/bash
