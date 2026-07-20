"""Mechanism-of-action assignment for sci-Plex drugs."""

from __future__ import annotations

import re

MOA_RULES = [
    ("HDAC", r"stat|HDAC|vorinostat|givinostat|belinostat|dacinostat|pracinostat|quisinostat|tucidinostat|abexinostat|panobinostat|entinostat|mocetinostat"),
    ("MEK/KRAS", r"trametinib|selumetinib|cobimetinib|refametinib"),
    ("HSP90", r"espimycin|geldanamycin|luminespib|SNX"),
    ("mTOR", r"temsirolimus|everolimus|sirolimus|ridaforolimus|deforolimus"),
    ("Aurora", r"alisertib|barasertib|danusertib|MLN8237"),
    ("CDK", r"roscovitine|palbociclib|ribociclib|abemaciclib|dinaciclib"),
    ("Microtubule", r"docetaxel|paclitaxel|vinblastine|vincristine|patupilone|epothilone"),
    ("RTK", r"nintedanib|erlotinib|gefitinib|afatinib|osimertinib|sorafenib|sunitinib"),
    ("BET", r"JQ1|birabresib|OTX015|I-BET"),
]

MOA_COLORS = {
    "HDAC": "#D55E00",
    "MEK/KRAS": "#0072B2",
    "HSP90": "#E69F00",
    "mTOR": "#009E73",
    "Aurora": "#CC79A7",
    "CDK": "#56B4E9",
    "Microtubule": "#666666",
    "RTK": "#F0E442",
    "BET": "#8B4513",
    "Other": "#999999",
}


def assign_moa(drug: str) -> str:
    name = drug.lower()
    for label, pattern in MOA_RULES:
        if re.search(pattern, name, flags=re.I):
            return label
    return "Other"
