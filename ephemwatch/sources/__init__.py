"""Data sources. Each light-curve source has the same three methods, so the
pipeline does not know if its data come from TESS, local files or simulations:

    available_sectors() -> list[int]
    targets_in_sector(sector, planets) -> list[Planet]
    get_lightcurve(planet, sector) -> LightCurve | None
"""
