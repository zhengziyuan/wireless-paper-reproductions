"""Explicit labels independent of the input plan and of timing inventories."""
from scope import PAPERS
COMM,SENSE,ISAC,MA,COOP,HOT=PAPERS

TITLES={
    COMM:['Two-element radiation pattern','Four-element radiation pattern','Rectangular aperture allocation',
          'Element budget and split','User count and worst SNR'],
    SENSE:['Closed-form SINR pattern','Optimized SINR pattern','Peak-to-sidelobe pattern',
           'SINR iterations','Fairness violation','Power sweep, optimized','Power sweep, closed form',
           'Aperture at fixed positions, optimized','Aperture at fixed positions, closed form',
           'First-layer width, optimized','First-layer width, closed form',
           'Directions, optimized','Directions, closed form','RIS comparison by power','RIS comparison by target count'],
    ISAC:[f'Power, {metric}, b = {b}' for metric in ('utility','rate','NMSE') for b in (0,2)]+
         [f'{axis}, {metric}' for axis in ('BS antennas','Users','Rotation') for metric in ('utility','rate','NMSE')]+
         ['Rate and pattern error'],
    MA:['MRT convergence','ZF convergence','Power, six antennas, κ = 100','Power, six antennas, κ = 6',
        'Rician factor, six antennas','Rician factor, four antennas','Area, six antennas','Area, four antennas',
        'User sweep at high Rician factor','User sweep at moderate Rician factor',
        'Correlated MRT, N = 8','Correlated ZF, N = 8','Correlated MRT, N = 6',
        'Correlated ZF, N = 6','User location errors','Antenna position errors',
        'Grid search, four antennas','Grid search, six antennas'],
    COOP:['LEO power, 20 dB','LEO power, 0 dB','Interference, 20 dB','Interference, 0 dB','Subsurfaces, 20 dB',
          'Subsurfaces, 0 dB','Ground link, 0 dB','Ground link, 10 dB','Ground link, 20 dB',
          'Multi- and single-satellite schemes','Published multi- and single-satellite comparison',
          'Execution and CPU times'],
    HOT:['AO iterations','Average CPU time','Users and sum rate','Sum-rate CDF','Per-user mean','Per-user CDF',
         'Rician factor','Elements per subsurface','Statistical CSI and sum rate']
}


def title(p,kind,n):
    return 'System parameters' if kind=='table' else TITLES[p][n-(7 if p==COMM else 3 if p==MA else 2)]
