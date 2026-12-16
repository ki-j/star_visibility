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
Thank you to Matthew Clay and Jessica Diamond for your contributions to this script.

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
from matplotlib import rc
#rc('text', usetex=True)
#plt.rcParams["font.family"] = "serif"
#plt.rcParams["font.serif"] = ["Times New Roman"]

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
import compass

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
eph = load(os.path.relpath('./skydata/de421.bsp'))

with open(os.path.relpath('./skydata/hip_main.dat'), 'rb') as f:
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
        self.position = earth.at(t).observe(self.Star)
        self.x = projection(self.position)[0]
        self.y = projection(self.position)[1]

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

    def plot_crosshair(self):
        cross_start=0
        cross_end=0.04
        if np.sqrt(self.x**2 + self.y**2) < 1:
            ax.annotate("",
                        xy=(self.x+cross_end,self.y+cross_end),
                        xytext=(self.x+cross_start,self.y+cross_start),
                        arrowprops=dict(
                            arrowstyle="-",
                            color=crosshair_colour,
                            lw=1,
                            ls="-")
                        )
            ax.annotate("",
                        xy=(self.x+cross_end,self.y-cross_end),
                        xytext=(self.x+cross_start,self.y-cross_start),
                        arrowprops=dict(
                            arrowstyle="-",
                            color=crosshair_colour,
                            lw=1,
                            ls="-")
                        )
            ax.annotate("",
                        xy=(self.x-cross_end,self.y+cross_end),
                        xytext=(self.x-cross_start,self.y+cross_start),
                        arrowprops=dict(
                            arrowstyle="-",
                            color=crosshair_colour,
                            lw=1,
                            ls="-")
                        )        
            ax.annotate("",
                        xy=(self.x-cross_end,self.y-cross_end),
                        xytext=(self.x-cross_start,self.y-cross_start),
                        arrowprops=dict(
                            arrowstyle="-",
                            color=crosshair_colour,
                            lw=1,
                            ls="-")
                        )   
 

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

    def plot_crosshair(self):
        cross_start=0
        cross_end=0.04
        ax.annotate("",
                    xy=(self.x+cross_end,self.y+cross_end),
                    xytext=(self.x+cross_start,self.y+cross_start),
                    arrowprops=dict(
                        arrowstyle="-",
                        color='darkviolet',
                        lw=1,
                        ls="-")
                    )
        ax.annotate("",
                    xy=(self.x+cross_end,self.y-cross_end),
                    xytext=(self.x+cross_start,self.y-cross_start),
                    arrowprops=dict(
                        arrowstyle="-",
                        color='darkviolet',
                        lw=1,
                        ls="-")
                    )
        ax.annotate("",
                    xy=(self.x-cross_end,self.y+cross_end),
                    xytext=(self.x-cross_start,self.y+cross_start),
                    arrowprops=dict(
                        arrowstyle="-",
                        color='darkviolet',
                        lw=1,
                        ls="-")
                    )        
        ax.annotate("",
                    xy=(self.x-cross_end,self.y-cross_end),
                    xytext=(self.x-cross_start,self.y-cross_start),
                    arrowprops=dict(
                        arrowstyle="-",
                        color='darkviolet',
                        lw=1,
                        ls="-")
                    )   
 
 
targets = []
for i in range(len(cfg.starname)):
    targets.append(target(cfg.starname[i], cfg.RA[i], cfg.DEC[i]))


# -------------------------------
#   Gridlines
# -------------------------------
# Azimuth at equal altitudes
def altaz_to_xy(alt_deg, az_deg):
    """ convert alt/az to chart x,y using the same projection as the stars """
    alt_arr, az_arr = np.broadcast_arrays(np.asarray(alt_deg, dtype=float), #asarray convert each input into np float, broadcast expands to common shape
                                          np.asarray(az_deg, dtype=float))
    altaz = observer.from_altaz(alt_degrees=alt_arr, az_degrees=az_arr) #Creates sky direction for each alt/az pair
    ra1, dec1, _ = altaz.radec() #Convert to equatorial coordinates
    return projection(earth.at(t).observe(Star(ra=ra1, dec=dec1)))
 
def plot_alt_rings(ax, step=10, label_az=0):
    az_all = np.linspace(0, 360, 361)
    for alt in range(0, 90, step):
        x1, y1 = altaz_to_xy(alt, az_all) #converting whole ring to chart coordinates
        if not alt == 0:
            ax.plot(x1, y1, linestyle=':', color='#fff8e7', linewidth=0.8, alpha=0.75)
        else:
            ax.plot(x1, y1, linestyle='-', color='#fff8e7', linewidth=2, alpha=0.5)
 
        lx, ly = altaz_to_xy(alt, label_az)
        if not alt == 0:
            ax.text(float(lx), float(ly), f'{alt}°', fontsize=8, color='gray',
                    ha='center', va='bottom')
 
#Altitudes at equal azimuth
# Definitions
def plot_az_spokes(ax, step=30):
    alt_all = np.linspace(0, 90, 181)
    for az in range(0, 360, step):
        x2, y2 = altaz_to_xy(alt_all, az)
        ax.plot(x2, y2, linestyle=':', color='gray', linewidth=0.8)
 
        #lx, ly = altaz_to_xy(0, az)
        #ax.text(1.06 * float(lx), 1.06 * float(ly), f'{az}°', fontsize=8,
        #        color='gray', ha='center', va='center')
 

# try the Zodiacal band

#Ecliptic is the apparent path of the sun, longitude is lam, latitude is beta
def ecliptic_to_xy(lam_deg, beta_deg):
    """ convert ecliptic lon/lat to chart x,y using the same projection as the stars """
    eps = np.radians(23.4392911)               #obliquity of the ecliptic (J2000) (basically 23.5 lol)
    #Convert angles to trig functions
    lam = np.radians(lam_deg)
    beta = np.radians(beta_deg)
    #Convert ecliptic angles to 3D vectors
    x = np.cos(beta) * np.cos(lam)
    y = np.cos(beta) * np.sin(lam)
    z = np.sin(beta)
    #Rotate about x axis by obliquity - turn ecliptic coordinates into equatorial ones
    y2 = y * np.cos(eps) - z * np.sin(eps)
    z2 = y * np.sin(eps) + z * np.cos(eps)
    #convert rotated vectors back into ra and dec
    ra = np.degrees(np.arctan2(y2, x)) % 360
    dec = np.degrees(np.arcsin(z2))
    return projection(earth.at(t).observe(Star(ra_hours=ra / 15, dec_degrees=dec)))
 
#band is 8 degrees either side of ecliptic
def plot_zodiacal_band(ax, half_width=8):
    #361 ecliptic longitudes for every degree covering the full circle
    lam = np.linspace(0, 360, 361)
    #3 lines projected - ecliptic centre, upper edge and lower edge
    xe, ye = ecliptic_to_xy(lam, 0)
    xu, yu = ecliptic_to_xy(lam, half_width)
    xl, yl = ecliptic_to_xy(lam, -half_width)
    #circle matches the horizon so it doesnt appear outside the circle.
    clip = Circle((0, 0), 1, transform=ax.transData)
    band = ax.fill(np.concatenate([xu, xl[::-1]]), np.concatenate([yu, yl[::-1]]),
                   color='gold', alpha=0.15, linewidth=0)
    for p in band:
        p.set_clip_path(clip)
    #Add the ecliptic in a dashed gold line
    line, = ax.plot(xe, ye, linestyle='--', color='gold', linewidth=0.8)
    line.set_clip_path(clip)


# -------------------------------
#   Plot
# -------------------------------
fig, ax = plt.subplots(figsize=(chart_size, chart_size))

# sky colour based on the Sun's position
sundist = np.sqrt(sun_x**2 + sun_y**2)
if sundist > 1.:
    skycolour = '#000520'
    text_colour = '#fff8e7'
    crosshair_colour = "#ebaaff"
elif 0.9 < sundist < 1.:
    skycolour = "#202D77"
    text_colour = '#fff8e7'
    crosshair_colour = '#ebaaff'
else:
    skycolour = "#87CEEB"
    text_colour = 'k'
    crosshair_colour = "#772a8f"

border = plt.Circle((0, 0), 1, color=skycolour, fill=True)
ax.add_patch(border)

marker_size = max_star_size * 10 ** (magnitude / -2.5)

ax.scatter(stars['x'][bright_stars], stars['y'][bright_stars],
           s=marker_size, color='#fff8e7', marker='.', linewidths=0, 
           zorder=2)

label_colour = "#fff8e7aa"
cardinal_colour = "#fff8e7dd"
#doughnut = plt.Circle((0,0),1.08, color="#702D03", fill=True, zorder=0)
#ax.add_patch(doughnut)
 
doughnut = Circle((0, 0), 1.08, facecolor="none", edgecolor="black")
ax.add_patch(doughnut)
 
im = ax.imshow(
    compass.texture,
    extent=[-1.1, 1.1, -1.1, 1.1],
    cmap=compass.wood_cmap,
    interpolation="bilinear"
)
im.set_clip_path(doughnut)

# annotate cardinal points
for c, a in zip(["N", "E", "S", "W"], [90, 180, 270, 360]):
    ax.annotate(c, (np.deg2rad(a),1.04), xycoords="polar", color=cardinal_colour, 
                fontsize=15,fontweight="bold", horizontalalignment='center', 
                verticalalignment='center')

# annotate azimuth degrees
labels = [" ","300","330"," ","30","60"," ", "120","150"," ", "210", "240"]
angles = [0,30,60,90,120,150,180,210,240,270,300,330,360]
rotations = [0.0 if l == " " else float(l) for l in labels]

for a,l,r in zip(angles, labels, rotations):
    ax.annotate(l, (np.deg2rad(a), 1.04), xycoords="polar", color=label_colour, 
                fontsize=10, fontweight="bold", horizontalalignment='center', 
                verticalalignment='center', rotation=r)

horizon = Circle((0, 0), radius=1, transform=ax.transData)
for col in ax.collections:
    col.set_clip_path(horizon)

# altaz
plot_alt_rings(ax)
plot_az_spokes(ax)
 
# zenith
ax.plot(0, 0, marker='+', color='red', markersize=12, label='Zenith')
ax.set_aspect('equal')
 
# zodiacal band
plot_zodiacal_band(ax)

# plot targets and crosshairs
for T in range(len(cfg.starname)):
    targetstar = targets[T]
    #plt.plot(targetstar.x,targetstar.y, marker='x', markersize=8,color='white')
    c_squared = targetstar.x **2 + targetstar.y **2
    targetstar.plot_crosshair()
 
    if c_squared > 1:
        continue
    if " " in targetstar.name:
        TargetName = targetstar.name.replace(" ","\n")
        plt.annotate(TargetName, (targetstar.x-0.02,targetstar.y-0.10), fontsize=8, color=text_colour)
    else:
        plt.annotate(targetstar.name, (targetstar.x-0.02,targetstar.y-0.07), fontsize=8, color=text_colour)

# plot sun and moon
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

ax.set_title(rf"Sky Map $|$ {date_formatted} UTC", fontsize=25)

# limits
ax.set_xlim(-1.1, 1.1)
ax.set_ylim(-1.1, 1.1)
plt.axis('off')

plt.show()
