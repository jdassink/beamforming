"""
Information on the source: origin time, distance and back azimuth
"""
from dataclasses import dataclass

import numpy as np


@dataclass
class Source:
    time: np.datetime64
    distance: float                 # km
    back_azimuth: float = None      # degrees


def get_source(event, latitude=None, longitude=None):
    """
    Source from an ObsPy Event, or a dictionary with time and either latitude and
    longitude, or distance (km) and optionally back_azimuth

    latitude and longitude are those of the array.
    """
    if hasattr(event, 'events'):                # Catalog
        if len(event) != 1:
            raise ValueError(f'one event is needed, not {len(event)}')
        event = event[0]
    if hasattr(event, 'preferred_origin'):
        origin = event.preferred_origin() or (event.origins[0] if event.origins else None)
        if origin is None:
            raise ValueError('the event has no origin')
        event = {name: getattr(origin, name) for name in ('time', 'latitude', 'longitude')}

    unknown = set(event) - {'time', 'latitude', 'longitude', 'distance', 'back_azimuth', 'name'}
    if unknown:
        raise ValueError(f'unknown event information: {", ".join(sorted(unknown))}')
    if event.get('time') is None:
        raise ValueError('the event needs an origin time')
    time = event['time']
    time = np.datetime64(time.ns, 'ns') if hasattr(time, 'ns') else \
        np.datetime64(str(time).rstrip('Z')).astype('datetime64[ns]')

    if event.get('distance') is not None:
        return Source(time, float(event['distance']), event.get('back_azimuth'))
    if event.get('latitude') is None or event.get('longitude') is None:
        raise ValueError('the event needs a latitude and longitude, or a distance in km')
    if latitude is None or longitude is None:
        raise ValueError('the position of the array is not known: give the distance (km) of the event')

    from obspy.geodetics import gps2dist_azimuth
    metres, back_azimuth, _ = gps2dist_azimuth(latitude, longitude, event['latitude'], event['longitude'])
    return Source(time, metres/1e3, back_azimuth)
