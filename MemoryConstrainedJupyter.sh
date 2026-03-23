#!/bin/bash
# Or run jupyter directly in a cgroup:
systemd-run --user --scope -p MemoryMax=40G jupyter-lab
