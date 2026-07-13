"""Solar position for Al Safa 2 Park, Dubai — NOAA solar geometry.

Implements the standard NOAA General Solar Position Calculations
(https://gml.noaa.gov/grad/solcalc/solareqns.PDF): fractional year,
equation of time, solar declination, true solar time, hour angle,
and from those the solar elevation and azimuth.

Site: Al Safa 2 Park, Dubai (25.163543 N, 55.230825 E), UTC+4.
All angles in degrees unless noted. Vectorized over local hour.
"""

import numpy as np

# ---- Site constants: Al Safa 2 Park, Dubai ---------------------------------
LAT = 25.163543          # deg N
LON = 55.230825          # deg E (east positive)
TZ = 4.0                 # UTC offset, hours (Gulf Standard Time, no DST)


def fractional_year(day_of_year, local_hour):
    """NOAA fractional year gamma in radians (365-day year)."""
    return 2.0 * np.pi / 365.0 * (day_of_year - 1 + (local_hour - 12.0) / 24.0)


def equation_of_time(gamma):
    """Equation of time in minutes (NOAA)."""
    return 229.18 * (0.000075
                     + 0.001868 * np.cos(gamma)
                     - 0.032077 * np.sin(gamma)
                     - 0.014615 * np.cos(2 * gamma)
                     - 0.040849 * np.sin(2 * gamma))


def declination(gamma):
    """Solar declination in radians (NOAA)."""
    return (0.006918
            - 0.399912 * np.cos(gamma)
            + 0.070257 * np.sin(gamma)
            - 0.006758 * np.cos(2 * gamma)
            + 0.000907 * np.sin(2 * gamma)
            - 0.002697 * np.cos(3 * gamma)
            + 0.00148 * np.sin(3 * gamma))


def solar_position(day_of_year, local_hour, lat=LAT, lon=LON, tz=TZ):
    """Solar elevation and azimuth for local clock time.

    Parameters
    ----------
    day_of_year : int or array — 1..365
    local_hour : float or array — local clock time in decimal hours

    Returns
    -------
    (elevation_deg, azimuth_deg) — azimuth clockwise from true north.
    Elevation is geometric (no atmospheric refraction).
    """
    day_of_year = np.asarray(day_of_year, dtype=float)
    local_hour = np.asarray(local_hour, dtype=float)

    gamma = fractional_year(day_of_year, local_hour)
    eqtime = equation_of_time(gamma)          # minutes
    decl = declination(gamma)                 # radians

    # True solar time (minutes) and hour angle (degrees)
    time_offset = eqtime + 4.0 * lon - 60.0 * tz
    tst = local_hour * 60.0 + time_offset
    ha = np.radians(tst / 4.0 - 180.0)

    lat_r = np.radians(lat)

    # Solar zenith
    cos_zen = (np.sin(lat_r) * np.sin(decl)
               + np.cos(lat_r) * np.cos(decl) * np.cos(ha))
    cos_zen = np.clip(cos_zen, -1.0, 1.0)
    zen = np.arccos(cos_zen)
    elevation = 90.0 - np.degrees(zen)

    # Solar azimuth, clockwise from north
    sin_zen = np.sin(zen)
    with np.errstate(divide="ignore", invalid="ignore"):
        cos_az = np.where(
            sin_zen > 1e-9,
            (np.sin(decl) - np.sin(lat_r) * cos_zen) / (np.cos(lat_r) * sin_zen),
            1.0,
        )
    cos_az = np.clip(cos_az, -1.0, 1.0)
    az = np.degrees(np.arccos(cos_az))
    # Before solar noon (ha < 0) the sun is in the east; after, mirror to west.
    azimuth = np.where(ha > 0, 360.0 - az, az) % 360.0

    return elevation, azimuth


# Convenience: day-of-year for the two solstices (non-leap year)
JUN_21 = 172
DEC_21 = 355


if __name__ == "__main__":
    print(f"Site: Al Safa 2 Park, Dubai  ({LAT} N, {LON} E, UTC+{TZ:g})\n")
    for label, doy in (("Jun 21", JUN_21), ("Dec 21", DEC_21)):
        print(f"{label} — local hour, elevation, azimuth")
        for h in range(6, 20):
            el, az = solar_position(doy, float(h))
            flag = "" if el > 0 else "  (sun below horizon)"
            print(f"  {h:02d}:00   {float(el):7.2f} deg   {float(az):7.2f} deg{flag}")
        print()
