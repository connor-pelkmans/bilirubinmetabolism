"""
BilirubinLobule.py
==================
CC3D 4.8.0 main script -- Virtual Hepatic Lobule: Bilirubin Clearance Model
Fu et al. 2018 NET architecture + Bilirubin_Metabolism_V2.xml SBML per hepatocyte

Open BilirubinLobule.xml in CC3D Player; this file is loaded automatically
as the Python steppable script registered in the XML's <Steppables> block,
OR run via CompuCellSetup in batch mode.
"""

from cc3d import CompuCellSetup
from BilirubinLobuleSteppables import (
    LobuleSinusoidConstruction,
    LobuleHepatocyteConstruction,
    BilirubinTransport,
)

CompuCellSetup.register_steppable(steppable=LobuleSinusoidConstruction(frequency=1))
CompuCellSetup.register_steppable(steppable=LobuleHepatocyteConstruction(frequency=1))
CompuCellSetup.register_steppable(steppable=BilirubinTransport(frequency=1))

CompuCellSetup.run()
