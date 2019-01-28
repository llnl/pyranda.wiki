# Compressible Turbulent Boundary Layer

Pyranda is capable of solving computationally intensive flows, with millions (perhaps billions?) of grid points.  This example uses a mesh with > 3.2 million points to solve LES of a compressible turbulent boundary layer.

An advanced inlet boundary condition is used (Digital Filtering) which helps to establish a spatially evolving turbulent boundary layer.

This case can be [found](https://github.com/LLNL/pyranda/blob/master/examples/TBL3D.py) in the examples directory and was run on 256 processors for approximately 30 minutes to generate 2-3 flow through times.  