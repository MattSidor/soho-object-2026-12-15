# Raw inputs

Files exactly as downloaded. **Never edit them.** Everything else in this repository is made from them, or from the tables one folder up.

Check your copy:

```sh
cd data/raw && shasum -a 256 -c SHA256SUMS
```

| Path | What it is | Source | Downloaded |
|---|---|---|---|
| `lasco-c3/261215/` | 31 LASCO C3 level-0.5 FITS files: every full-size frame from 33898426 to 33898458, 15 December 2026, 17:06 to 23:30 UTC. The shower is in 33898441 and the object in 33898442 to 33898450. | [NASA near-real-time archive](https://umbra.nascom.nasa.gov/pub/lasco/lastimage/level_05/261215/c3/) | 18 Dec 2026 |
| `lasco-c3/261203/` | 39 LASCO C3 level-0.5 FITS files from 3 December 2026, with the star Antares in view. They give the model of a point source. `measure_positions.py` uses 8 and `remeasure.py` 34. | [Same archive](https://umbra.nascom.nasa.gov/pub/lasco/lastimage/level_05/261203/c3/) | 18 Dec 2026 |
| `lasco-c2/261215/` | 23 LASCO C2 level-0.5 FITS files: every full-size frame from 23909928 to 23909952, 15 December 2026, 19:00 to 23:37 UTC. For the check that the object is not in C2’s view. | [Same archive](https://umbra.nascom.nasa.gov/pub/lasco/lastimage/level_05/261215/c2/) | 18 Dec 2026 |
| `lasco-manifest.csv` | Header values, checksum and address of each FITS file. Made by `code/raw_manifest.py`. | | |
| `video/SOHO.mp4` | The public timelapse that started this work: 425 frames, 1024 × 1024, 13 December 09:42 to 17 December 09:30 UTC. | SOHO (ESA & NASA) | 17 Dec 2026 |
| `catalogs/hipparcos.csv` | Positions, proper motions, magnitudes and colors of 25,640 Hipparcos stars brighter than Hp 7.6. | [Gaia archive](https://gea.esac.esa.int/archive/), table `public.hipparcos_newreduction` | 18 Dec 2026 |
| `ephemeris/` | JPL Horizons replies: the Sun, Moon, Mercury, Venus, ACE, Wind, DSCOVR and IMAP seen from SOHO on 15 December, and SOHO seen from Earth, July 2026 to January 2027 (Figure 1). `calibration.py` carries the Sun's positions in its code. | [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) | 18 Dec 2026 |

## Where to find more

The near-real-time folder these came from holds only about 16 days. NASA has two larger collections, checked on 18 December 2026:

| Collection | What it holds | Note |
|---|---|---|
| [SOHO quick-look server](https://sohoftp.nascom.nasa.gov/qkl/lasco/quicklook/level_05/) | Nearly every day since 1 January 2022, 15 December 2026 included | **The file numbers differ.** 33898442 here is 33911003 there, and 23909928 is a different exposure there. Match files by `DATE-OBS` and `TIME-OBS`, not by name. |
| [Permanent level-0.5 archive](https://umbra.nascom.nasa.gov/pub/lasco_level05/) | December 1995 onward | Files were in place up to 15 November 2026. The folder for 15 December 2026 was not there yet. Its files are numbered differently too. |

The files here are quick-look versions. The permanent versions may differ slightly, and comparing the two would be a useful check. Only headers were compared between the
quick-look server and these files, not pixels.

## The FITS files

Each is 1024 × 1024 pixels of 16-bit counts. Four 512 × 512 frames of the day were left out: 33898453 and 33898454 from C3, 23909938 and 23909939 from C2.
`code/lasco.py` reads them. It subtracts the detector offset (`OFFSET` in the header) and flips each image left to right, so that pixels match
the public video: (0, 0) is the center of the top-left pixel. Times in the analysis are mid-exposure: `TIME-OBS` plus half of `EXPTIME`.

## The video and the clip

`assets/soho-timelapse.mp4` is frames 239 to 273 of `video/SOHO.mp4`, counting from 0. The decoded frames are identical. `code/measure.py` uses
the clip.

## The exact queries

```sh
# Hipparcos stars
curl -G "https://gea.esac.esa.int/tap-server/tap/sync" \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT hip,ra,dec,pm_ra,pm_de,hp_mag,b_v FROM public.hipparcos_newreduction WHERE hp_mag<7.6"

# JPL Horizons. The Sun seen from SOHO:
horizons() {
  curl -G "https://ssd.jpl.nasa.gov/api/horizons.api" --data-urlencode "format=text" \
    --data-urlencode "COMMAND='$1'" --data-urlencode "CENTER='$2'" --data-urlencode "START_TIME='$3'" \
    --data-urlencode "STOP_TIME='$4'" --data-urlencode "STEP_SIZE='$5'" --data-urlencode "QUANTITIES='$6'" \
    --data-urlencode "MAKE_EPHEM='YES'" --data-urlencode "EPHEM_TYPE='OBSERVER'" --data-urlencode "ANG_FORMAT='DEG'" \
    --data-urlencode "EXTRA_PREC='YES'" --data-urlencode "$7"
}
horizons 10 500@-21 '2026-12-15 17:00' '2026-12-16 00:00' 30m 1,20

# Moon 301, Mercury 199, Venus 299, ACE -92, Wind -8, DSCOVR -78 and IMAP -43, seen from SOHO:
horizons 301 @-21 '2026-12-15 20:00' '2026-12-15 23:00' 1h 1,9,20,23 "RANGE_UNITS='KM'"

# SOHO seen from Earth's center:
horizons -21 500@399 2026-07-18 2027-01-14 12d 1,20 "RANGE_UNITS='KM'"
```

## Rights

Images and video: courtesy of the SOHO/LASCO consortium. SOHO is a project of international cooperation between ESA and NASA.
[SOHO encourages educational and non-commercial use](https://soho.nascom.nasa.gov/data/summary/copyright.html). The star catalog comes from ESA
(Hipparcos, new reduction by F. van Leeuwen, 2007). The repository's CC BY 4.0 license does **not** cover anything in this folder.
