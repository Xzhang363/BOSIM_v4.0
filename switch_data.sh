#!/bin/bash

# BOSIM Database Switcher
# Usage: ./switch_data.sh [CONFIG_NAME]

# Define main configurations
declare -A configs
configs["PN-MR"]="MR/PN-MR"
configs["PIN-MR"]="MR/PIN-MR" 
configs["PN-MZI"]="MZ/PN-MZI"
configs["PIN-MZI"]="MZ/PIN-MZI"

if [ $# -eq 0 ]; then
    echo "Usage: $0 [CONFIG_NAME]"
    echo "Available configs: PN-MR, PIN-MR, PN-MZI, PIN-MZ"
    exit 1
fi

# Get target directory
if [[ -n "${configs[$1]}" ]]; then
    TARGET_DIR="${configs[$1]}"
else
    TARGET_DIR="$1"
fi

# Check if target directory exists
if [ ! -d "data/$TARGET_DIR" ]; then
    echo "Error: Database 'data/$TARGET_DIR' does not exist"
    exit 1
fi

# Update Makefile
sed -i "s|ln -s .* temp|ln -s $TARGET_DIR temp|" Makefile

# Run make install
make install

echo "✅ Successfully switched to $1"