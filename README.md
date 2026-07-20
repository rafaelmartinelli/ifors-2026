# IFORS 2026 Tutorial

This repository contains the source for the IFORS 2026 tutorial "Decomposition Methods for Discrete Optimization Problems", including the slides and the Julia code used in the Benders and Dantzig-Wolfe examples.

## Install dependencies

Each Julia package has its own environment. If you want to use these environments to install the dependencies, open a terminal in the package folder, run Julia, and then instantiate the packages:

```bash
cd <folder> # Benders-CFLP or DW-BPP
julia
] # to enter package mode
activate . # to activate the local environment
instantiate
```

Alternatively, you can install all packages in your global Julia environment:

```bash
julia
] # to enter package mode
add JuMP
add HiGHS
add Printf
add FacilityLocationProblems
add https://github.com/rafaelmartinelli/BPPLib.jl # it's not in Julia's registry yet
add Knapsacks
```

__Do not forget__ to :star:star:star: our packages! :grin:

## Links to the packages

- [FacilityLocationProblems.jl](https://github.com/rafaelmartinelli/FacilityLocationProblems.jl): Capacitated Facility Location Problems Lib (plus p-median, max covering)
- [Knapsacks.jl](https://github.com/rafaelmartinelli/Knapsacks.jl): Knapsack algorithms in Julia
- [BPPLib.jl](https://github.com/rafaelmartinelli/BPPLib.jl): Bin Packing and Cutting Stock Problems Lib

## Other packages

- [LotSizingProblems.jl](https://github.com/rafaelmartinelli/LotSizingProblems.jl): Lot Sizing Problems Lib
- [AssignmentProblems.jl](https://github.com/rafaelmartinelli/AssignmentProblems.jl): Assignment Problems Lib
- [InventoryRoutingProblems.jl](https://github.com/rafaelmartinelli/InventoryRoutingProblems.jl): Inventory Routing Problems Lib
- [CARPData.jl](https://github.com/rafaelmartinelli/CARPData.jl): Capacitated Arc Routing Problem Lib
- [MDVSP.jl](https://github.com/rafaelmartinelli/MDVSP.jl): Multiple-Depot Vehicle Scheduling Problem Lib
