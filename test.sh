#!/bin/bash

# Check if input file is provided
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <input_file.txt>"
    exit 1
fi

INPUT_FILE=$1

# Check if file exists
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: File '$INPUT_FILE' not found!"
    exit 1
fi

echo "==> Compiling C++ code..."
g++ main.cpp -o triangulate

if [ $? -ne 0 ]; then
    echo "Error: Compilation failed "
    exit 1
fi

echo "==> Running triangulation..."
./triangulate < "$INPUT_FILE"

if [ $? -ne 0 ]; then
    echo "Error: Program crashed "
    exit 1
fi

echo "==> Running visualization..."
python3 visualize.py

echo "==> Done "