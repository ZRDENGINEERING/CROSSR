"""Crossing review and culvert terrain burning prep (not wired to main_crossr.py).

candidates  CulvertCandidates: road x stream crossings with no inventory structure
check       CrossingCheck: DEM road profile across each structure vs its placement
"""
from .candidates import CulvertCandidates
from .check import CrossingCheck
