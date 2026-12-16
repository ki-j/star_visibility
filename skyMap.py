"""
SKYMAP
------

The aim of this script is to plot the night sky as it would look on an all-sky camera.
Cardinal points / altaz labels could be added for clarity.
Targets can be added to the plot to show their locations in the night sky.
The points could be toggled with a skycam feed if in an interactive window.

    TODO: Add cardinal points / altaz coordinate labels to the plot
    TODO: Plot given targets from input.py onto the sky map
    TODO: Add star trails showing the path of a given target
    TODO: Add arrows on star trails to show direction of movement
    TODO: Add constellations by joining known stars together (show_constellations=True)
    TODO: Get targets from SIMBAD

This work is based off the tutorial by Viyaleta Apgar (see 'Sky Map Demo.ipynb')

"""

# imports
import os
from datetime import datetime
from pytz import timezone, utc

import numpy as np
from matplotlib import cbook
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle

from skyfield.api import Star, load, wgs84
from skyfield.data import hipparcos
from skyfield.projections import build_stereographic_projection

from timezonefinder import TimezoneFinder

from astropy.time import Time
from astropy import units as u
# from astropy import constants as const
from astropy.visualization import time_support, quantity_support
quantity_support()
time_support()
from astropy.coordinates import SkyCoord, EarthLocation, get_body, Angle

import input as cfg # import the inputs from input.py
from helper_functions import night_grid

def trace():
    """ function to pause the script where called for debugging

        'c' to continue
        'q' to quit 
    """
    import pdb; pdb.set_trace()

# -------------------------------
#   Location
# -------------------------------
if cfg.observatory: 
    location = EarthLocation.of_site(cfg.observatory)
elif cfg.latitude is not None:
    location = EarthLocation(lat=cfg.latitude * u.deg, lon=cfg.longitude * u.deg,
                             height=cfg.elevation * u.m)

# convert from sexagidesimal to angles in degrees
lat = Angle(location.lat, unit=u.deg).deg
long = Angle(location.lon, unit=u.deg).deg
elev = location.height.value # elevation in m


# -------------------------------
#   Date
# -------------------------------
datenow = cfg.Observing_Date == 'now'
if datenow:
    now = str(Time.now())
    nowsec = now.split(':')[-1]
    date_formatted = now.removesuffix(f":{nowsec}")
    dt = datetime.strptime(str(date_formatted), '%Y-%m-%d %H:%M')
else:
    date = str(Time(cfg.Observing_Date))
    datesec = date.split(':')[-1]
    date_formatted = date.removesuffix(f":{datesec}")
    dt = datetime.strptime(str(date_formatted), '%Y-%m-%d %H:%M')


# define datetime and convert to utc based on our timezone
tf = TimezoneFinder()
timezone_str = tf.timezone_at(lat=lat, lng=long)
local = timezone(timezone_str)

# get UTC from local timezone and datetime
local_dt = local.localize(dt, is_dst=None)
utc_dt = local_dt.astimezone(utc)


# -------------------------------
#   Load celestial data
# -------------------------------
# de421 shows position of earth and sun in space
eph = load('skydata/de421.bsp')

with open('skydata/hip_main.dat', 'rb') as f:
    stars = hipparcos.load_dataframe(f)

printstars = False
if printstars:
    print(stars.head())


# -------------------------------
#   Define positions
# -------------------------------
# find location of earth and sun and set the observer position
sun = eph['sun']
moon = eph['moon']
earth = eph['earth']


# define observation time from our UTC datetime
ts = load.timescale()
t = ts.from_datetime(utc_dt)

# define an observer using the world geodetic system data
observer = wgs84.latlon(latitude_degrees=lat, longitude_degrees=long).at(t)

# define the position in the sky where we will be looking
position = observer.from_altaz(alt_degrees=90, az_degrees=0)

# center the observation point in the middle of the sky
ra, dec, distance = observer.radec()
center_object = Star(ra=ra, dec=dec)

# find where our center object is relative to earth and build a projection with 180 degree view
center = earth.at(t).observe(center_object)
projection = build_stereographic_projection(center)
field_of_view_degrees = 180.0

# calculate star positions and project them onto a plain space
star_positions = earth.at(t).observe(Star.from_dataframe(stars))
stars['x'], stars['y'] = projection(star_positions)

# print(stars['x'][1], stars['y'][1])


# -------------------------------
#   Define chart
# -------------------------------
chart_size = 10
max_star_size = 100
limiting_magnitude = 10

bright_stars = (stars.magnitude <= limiting_magnitude)
magnitude = stars['magnitude'][bright_stars]

deg = u.degree
m = u.meter
location = EarthLocation(lat=lat*deg, lon=long*deg, height=elev*m)
time = Time(date_formatted, location=location)
# sun = get_body('sun', time)
# moon = get_body('moon', time)

sun_position = earth.at(t).observe(sun)
sun_x, sun_y = projection(sun_position)
moon_position = earth.at(t).observe(moon)
moon_x, moon_y = projection(moon_position)


# -------------------------------
#   Targets
# -------------------------------
class target:
    def __init__(self, name, ra, dec):
        self.name = name
        self.ra = ra
        self.dec = dec
        self.coords = SkyCoord(ra=self.ra, dec=self.dec, frame='icrs')
        self.Star = Star(ra_hours=self.to_value(self.ra), dec_degrees=self.to_value(self.dec))

    def to_value(self, coord:str):
        """ enter a sexigedesimal coordinate as a string and get its value """
        coord_type = ('ra' if 'h' in coord else 'dec') # check if ra or dec coords
        large_separation_value = ('h' if coord_type == 'ra' else 'd') # use 'h' or 'd' depending on whteher the value is ra or dec

        seconds = coord.split('m')[-1][:-1] # get the value of seconds, remove the final character 's'
        secondless = coord.replace(f"{seconds}s", "") # remove seconds from string

        minutes = secondless.split(large_separation_value)[-1][:-1] # get the value of minutes, remove the final character 'm'
        minuteless = coord.replace(f"{minutes}m", "") # remove minutes from string

        hourdeg = minuteless.split(large_separation_value)[0] # get the degrees or hours
        return float(hourdeg) + float(minutes)/60 + float(seconds)/3600

targets = []
for i in range(len(cfg.starname)):
    targets.append(target(cfg.starname[i], cfg.RA[i], cfg.DEC[i]))


# -------------------------------
#   Plot
# -------------------------------
fig, ax = plt.subplots(figsize=(chart_size, chart_size))

# sky colour based on time
hour = int(str(time).split(' ')[1].split(':')[0])
if hour < 6:
    skycolour = '#000520'
elif 6 <= hour < 7:
    skycolour = "#060F3F"
elif 7 <= hour < 8:
    skycolour = "#202D77"
elif 8 <= hour < 16:
    skycolour = "#87CEEB"
elif 16 <= hour < 17:
    skycolour = "#202D77"
elif 17 <= hour < 18:
    skycolour = "#060F3F"
else:
    skycolour = '#000520'

border = plt.Circle((0, 0), 1, color=skycolour, fill=True)
ax.add_patch(border)

marker_size = max_star_size * 10 ** (magnitude / -2.5)

ax.scatter(stars['x'][bright_stars], stars['y'][bright_stars],
           s=marker_size, color='#fff8e7', marker='.', linewidths=0, 
           zorder=2)

horizon = Circle((0, 0), radius=1, transform=ax.transData)
for col in ax.collections:
    col.set_clip_path(horizon)

# read image files
sunimg = os.path.realpath("imgs/sun_visplot.png")
sun_image = plt.imread(sunimg, format='png')
moonimg = os.path.realpath("imgs/moon_visplot.png")
moon_image = plt.imread(moonimg, format='png')

# draw image
imgscale = 3508/2480
imgxfctr = 0.1 * imgscale
imgyfctr = 0.1

ax.imshow(sun_image, extent=[sun_x-imgxfctr, sun_x+imgxfctr, sun_y-imgyfctr, sun_y+imgyfctr], aspect='auto', cmap='gray', zorder=3)
ax.imshow(moon_image, extent=[moon_x-imgxfctr, moon_x+imgxfctr, moon_y-imgyfctr, moon_y+imgyfctr], aspect='auto', cmap='gray', zorder=4)


ax.set_title(f"Sky Map | {date_formatted.split(' ')[0]}", fontsize=25)


# limits
ax.set_xlim(-1, 1)
ax.set_ylim(-1, 1)
# plt.axis('off')

plt.show()