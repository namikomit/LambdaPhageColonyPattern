# LambdaPhageColonyPattern
G. Stephenson, A. S. Nadig, T. Parmar, K. V. Kumar, N. Mitarai, S. Krishna and S. Thutupalli: Interplay of mechanics, growth and viral infection dynamics in a spatially expanding bacterial colony.

BioRxiv (2025) https://doi.org/10.64898/2026.10.02.755697



The program simulates a colony of E. coli growing on a 2D square lattice while temperate phage infect it. It produces the model results in Figure 5 and Figures S6–S7 of the paper. Section 5 of the paper describes the model in full.

Requirements:
A Fortran compiler, such as gfortran

Build and run:
gfortran LatticeEPushP01_reparam.f

It gives progress of the code to standard inputs, and saves snap shot data (lasttice position and state of the lattice (bacteria's state (sensitive or lysogen, infected or noninfected, growth state, infection stage) and number of free particles) in fort.*

