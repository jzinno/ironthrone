#!/bin/bash

# Script to clean up nextflow stub run artifacts

echo "Cleaning up Nextflow stub run artifacts..."

# Remove HTML files
if ls *.html 1> /dev/null 2>&1; then
    echo "Removing HTML files..."
    rm -f *.html
else
    echo "No HTML files found"
fi

# Remove output directory
if [ -d "output" ]; then
    echo "Removing output directory..."
    rm -rf output
else
    echo "No output directory found"
fi

# Remove work directory
if [ -d "work" ]; then
    echo "Removing work directory..."
    rm -rf work
else
    echo "No work directory found"
fi

# Remove .nextflow files and directories
if ls .nextflow* 1> /dev/null 2>&1; then
    echo "Removing .nextflow* files and directories..."
    rm -rf .nextflow*
else
    echo "No .nextflow* files found"
fi

echo "Cleanup complete!"
