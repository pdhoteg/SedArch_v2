"""High-energy events: tsunami, storm and flood deposits.

boulders    threshold flow speed of coastal boulders (Nandasena et al. 2011;
            Nott 2003 for comparison) and flow depths for given Froude
            numbers (after the critique of Cox et al. 2020)
sandsheet   suspended load of a steady flow, the sand sheet it leaves and
            the flow that left a given sheet (after Jaffe and Gelfenbaum
            2007), with the vertical grading of the sheet
advection   flow depth and speed from the largest moved grain and the inland
            reach of suspended sand (Moore et al. 2007)
physics     settling velocity, threshold of motion, eddy viscosity, roughness

Command line: python3 -m sedarch.highEnergyEvents <input.toml>
(see __main__.py for the input tables).
"""
