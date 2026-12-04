"""Data sources. Every light-curve source implements the same three methods,
so the pipeline cannot tell real TESS data from local files or simulations:

    available_sectors() -> list[int]
    targets_in_sector(sector, planets) -> list[Planet]
    get_lightcurve(planet, sector) -> LightCurve | None
"""
