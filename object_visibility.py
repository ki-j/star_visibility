"""
OBJECT VISIBILITY
-----------------

The aim of this script is to plot the night sky showing altitudes and azimuths on a single plot.
Multiple targets can be added in input.py.
Telescope limits can also be added.

Thank you to George Hookway for your contributions to this script.

"""

import os
import warnings

import numpy as np
import matplotlib
import matplotlib.dates as mdates
import datetime
from matplotlib import pyplot as plt
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils.exceptions import AstropyWarning

matplotlib.rc('text', usetex=True)
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman"]

import input as cfg # import the inputs from input.py
from helper_functions import compute_night, hhmm

warnings.simplefilter('ignore', AstropyWarning)  # don't silence *all* warnings

# convert times to datetimes
def dt(t):
    """astropy Time -> UTC datetime(s) for matplotlib (see the axvline/time_support issue)"""
    return t.utc.to_datetime()


# -------------------------------
#   Location
# -------------------------------
# if an observatory is given use it, otherwise use the coordinates given
if cfg.observatory: 
    location = EarthLocation.of_site(cfg.observatory)
elif cfg.latitude is not None:
    location = EarthLocation(lat=cfg.latitude * u.deg, lon=cfg.longitude * u.deg,
                             height=cfg.elevation * u.m)
else:
    raise ValueError("Set either 'observatory' or latitude/longitude/elevation in input.py")


# -------------------------------
#   Observing date
# -------------------------------
# 'now' -> tonight if it's after local mean noon, otherwise last night if 'now' is in the morning
now = Time.now()
plotnow = cfg.Observing_Date == 'now'
if plotnow:
    local = now + location.lon.wrap_at(180 * u.deg).hour * u.hour # set the local noon (wrap longitude between -180 and 180 degrees)
    evening = (local - 12 * u.hour).strftime('%Y-%m-%d') # return the evening as yyyy-mm-dd
    
    nowsec = str(now).split(':')[-1]
    date_formatted = str(now).removesuffix(f":{nowsec}")
else:
    if len(str(cfg.Observing_Date)) > 1:
        evening = cfg.Observing_Date.split(' ')[0]
    else:
        evening = cfg.Observing_Date


# -------------------------------
#   Targets
# -------------------------------
targets = SkyCoord(ra=cfg.RA, dec=cfg.DEC, frame='icrs')  # one vector SkyCoord
names = cfg.starname


# -------------------------------
#   Telescope
# -------------------------------
# include telescopes and their limits
TELESCOPES = {
    'none': dict(name='none', lower_shutter=None, lower_limit=None, dead_zone=None),
    'INT': dict(name='INT (2.5 m)', lower_shutter=33, lower_limit=20, dead_zone=None),
    'TNG': dict(name='TNG (3.58 m)', lower_shutter=None, lower_limit=14, dead_zone=89),
    'UBO': dict(name='UBO (0.40 m)', lower_shutter=None, lower_limit=15, dead_zone=None)
}
tel = next((TELESCOPES[k] for k in TELESCOPES if getattr(cfg, k, False)),
           dict(name='none', lower_shutter=None, lower_limit=None, dead_zone=None))


# -------------------------------
#   Calculate night
# -------------------------------
# (optional) pass site weather here in compute_night (e.g. pressure=775*u.hPa, temperature=8*u.deg_C)
res = compute_night(location, evening, targets)
sunset, sunrise, tw = res['sunset'], res['sunrise'], res['twilight']
if sunset is None or sunrise is None:
    raise RuntimeError("The Sun does not set/rise on this night at this site")


# -------------------------------
#   Create visplot
# -------------------------------
fig, ax = plt.subplots(1, 2, figsize=[20, 9], width_ratios=[12, 1])
text_y = 65
back = '#000510'
xlim = [sunset - 0.75 * u.hour, sunrise + 0.75 * u.hour]
if plotnow:
    xlim = [min(xlim[0], now - 0.75 * u.hour), max(xlim[1], now + 0.75 * u.hour)]


def vline_label(t, label, colour, left, **kw):
    """ for important times (sunrise/set, twilights, now) plot a vline and annotate """
    ax[0].annotate(f'{label}: {hhmm(t)}', (dt(t + (-17 if left else 11) * u.min), text_y),
                color=colour, rotation=90, fontsize=8, fontweight='bold', **kw)


# sunrise/set
for t, lbl, left in [(sunset, 'Sunset', False), (sunrise, 'Sunrise', True)]:
    ax[0].axvline(dt(t), color='red', linestyle='dashed', alpha=0.75)
    vline_label(t, lbl, 'red', left)
ax[0].axvspan(dt(sunset), dt(sunrise), color=back, alpha=0.4)

# twilight
twilights = {'civil': ('k', 1.0), 'nautical': ('#909090', 1.0), 'astronomical': ('white', 0.7)}
for key, (colour, a) in twilights.items():
    eve, morn = tw[key]
    if eve is None or morn is None: # e.g no astro twilight in the british summer
        print(f"No {key} darkness on this night.")
        continue
    ax[0].axvspan(dt(eve), dt(morn), color=back, alpha=0.5)
    vline_label(eve, key.capitalize(), colour, True, alpha=a)
    vline_label(morn, key.capitalize(), colour, False, alpha=a)

# targets + moon separation labels
colours = ['#005F73', '#0A9396', '#94D2BD', '#E9D8A6', '#EE9B00', '#CA6702', '#BB3E03', '#AE2012']
times = res['times']
times_dt = dt(times)  # convert the times to datetimes
in_view = (times > xlim[0]) & (times < xlim[1]) # can we see the target?
label_idx = np.nonzero(in_view)[0][::max(1, in_view.sum() // 15)]
cmap = plt.get_cmap('twilight')

for i, (name, tgt) in enumerate(zip(names, res['targets'])):
    # plot target and annotate with moon distance labels
    cs = ax[0].scatter(times_dt, tgt['alt'], alpha=0.75, c=tgt['az'], cmap=cmap)
    for j in label_idx:
        if 0 < tgt['alt'][j] < 90:
            ax[0].annotate(f"{tgt['moon_sep'][j]:.0f}", (times_dt[j], tgt['alt'][j]-3), fontsize=10, color='cornflowerblue')
            ax[0].annotate(i+1, (times_dt[j], tgt['alt'][j]+3), fontsize=10, color='white')
    # print the transit time for the target
    if tgt['transit_time'] is not None:
        print(f"{name}: transit {hhmm(tgt['transit_time'])}, altitude {tgt['transit_alt']:.1f} deg")

    # # For legend
    # ax[0].scatter(np.nan, np.nan, color='white', label=f'{i+1} - {name}')

cbar = plt.colorbar(cs)
cbar.ax.tick_params(axis='x')
cbar.ax.set_ylabel('Azimuth [deg]')
cbar.ax.secondary_yaxis('left')
cbar.ax.set_yticks([0, 45, 90, 135, 180, 225, 270, 315, 360], ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW', 'N'])

# add the moon to the plot as a dashed grey line
ax[0].plot(times_dt, res['moon_alt'], color='grey', linestyle='dashed', alpha=0.75, label='Moon')

# add a vline for the current time if viewing today's date
if plotnow:
    ax[0].axvline(dt(now), color='cyan', linestyle='dashed')
    ax[0].annotate(hhmm(now), (dt(now - 17 * u.min), text_y), color='cyan', rotation=90,
                fontsize=8, fontweight='bold')


# telescope limits
lab_x = (tw['astronomical'][1] or sunrise) + 6 * u.min
# get telescope limits
for lo, hi, lbl, dy in [(0, tel['lower_shutter'], 'Lower shutter limit', -1.5),
                        (0, tel['lower_limit'], 'Lower telescope limit', -1.5),
                        (tel['dead_zone'], 90, 'Dead zone', -0.5)]:
    # continue if no limits given
    if lo is None or hi is None:
        continue
    # shade in limit zone and annotate
    ax[0].axhspan(lo, hi, color='k', alpha=0.3)
    ax[0].annotate(lbl, (dt(lab_x), (hi if lo == 0 else lo) + dy), color='orange',
                fontsize=8, fontweight='bold')

print(evening)
import pdb; pdb.set_trace()

# hourly ticks on the hour in UTC
ax[0].xaxis.set_major_locator(mdates.HourLocator())
ax[0].xaxis.set_major_formatter(mdates.DateFormatter('%H'))
ax[0].set_xlim(dt(xlim[0]), dt(xlim[1]))
ax[0].set_ylim(0, 90)
ax[0].set_xlabel('Time (UTC)', fontsize=14)
ax[0].set_ylabel('Altitude (degrees)', fontsize=14)
ax[0].set_title(fr'{date_formatted} $|$ lat={location.lat:.2f} long={location.lon:.2f} '
             fr'elev={location.height:.0f} $|$ telescope = {tel["name"]}', fontsize=14)
# ax[0].legend(labelcolor='blue')
# plt.tight_layout(w_pad=8., h_pad=4.)

for i, (name, tgt) in enumerate(zip(names, res['targets'])):
    ax[1].scatter(np.nan, np.nan, color='white', label=f'{i+1} - {name}')
ax[1].plot(np.nan, np.nan, color='grey', linestyle='dashed', alpha=0.75, label='Moon')
ax[1].legend(facecolor="#ffffff00", edgecolor="#ffffff00")
ax[1].axis('off')


# -------------------------------
#   Save visplot
# -------------------------------
obj = '_'.join(names).replace(' ', '_') if len(names) < 4 else 'multiple_objects'
os.makedirs('ims/visplot/', exist_ok=True) # shove it in a directory '/ims/'
for ext in ('pdf', 'png'): # save a pdf and png
    fig.savefig(f'ims/visplot/visplot_{date_formatted}.{ext}', bbox_inches='tight')
plt.show()
