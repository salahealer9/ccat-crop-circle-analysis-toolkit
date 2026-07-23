#!/usr/bin/env python3
"""
Build CCAT Pleiades catalogue from Gaia DR3.

Output columns required by scripts/pleiades_star_map_test.py:

name,ra_deg,dec_deg,mag,source

Here mag = Gaia DR3 phot_g_mean_mag.
Lower mag = brighter.
"""

from astroquery.gaia import Gaia
import pandas as pd

# SIMBAD M45 / Pleiades centre:
# ICRS J2000 = 03 46 24.2 +24 06 50
# Converted to decimal degrees:
RA0 = 56.6008333333
DEC0 = 24.1138888889

# Wide enough to include the bright visual Pleiades field.
# SIMBAD lists angular size ~76.86 arcmin diameter, but we use 1.5 deg
# radius to avoid cutting off visually relevant bright stars.
RADIUS_DEG = 1.5

# Pull more than 60 so the CCAT null can use random catalogue subsets too.
LIMIT = 200

query = f"""
SELECT TOP {LIMIT}
    source_id,
    ra,
    dec,
    phot_g_mean_mag
FROM gaiadr3.gaia_source
WHERE
    CONTAINS(
        POINT('ICRS', ra, dec),
        CIRCLE('ICRS', {RA0}, {DEC0}, {RADIUS_DEG})
    ) = 1
    AND phot_g_mean_mag IS NOT NULL
ORDER BY phot_g_mean_mag ASC
"""

print("Submitting Gaia DR3 query...")
job = Gaia.launch_job_async(query)
tbl = job.get_results()

df = tbl.to_pandas()

out = pd.DataFrame({
    "name": ["Gaia DR3 " + str(int(sid)) for sid in df["source_id"]],
    "ra_deg": df["ra"],
    "dec_deg": df["dec"],
    "mag": df["phot_g_mean_mag"],
    "source": [
        f"Gaia DR3 gaia_source; cone centre M45 SIMBAD; radius {RADIUS_DEG} deg; mag=phot_g_mean_mag"
    ] * len(df),
})

out = out.sort_values("mag", ascending=True).reset_index(drop=True)
out.to_csv("data/pleiades_catalog.csv", index=False)

print(f"Wrote data/pleiades_catalog.csv with {len(out)} rows")
print(out.head(15).to_string(index=False))
