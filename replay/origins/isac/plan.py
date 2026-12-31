"""All plotted settings and exact duplicates, independent of numerical results."""
from dataclasses import dataclass
from functools import lru_cache
from collections import OrderedDict
from channels import inputs, need
from model import Scene

STANDARD = {'Rot+Rot':(90,90),'Rot+Fix':(90,0),'Rot+None':(90,None),
            'Fix+Rot':(0,90),'Fix+Fix':(0,0),'Fix+None':(0,None)}
SWEEP = ('BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0')
WEIGHTS = tuple([j/10 for j in range(1,10)]+list(range(1,10))+
                list(range(10,100,10))+list(range(100,1001,100)))
POWERS = (26,28,30,32,34)
GROUPS = {
    'power0':((2,4,6),POWERS),
    'power2':((3,5,7),POWERS),
    'array':((8,9,10),range(4,9)),
    'users':((11,12,13),range(2,7)),
    'range':((14,15,16),range(0,91,9)),
    'weights':((17,),WEIGHTS),
    'rear-power':((),POWERS),
    'rear-array':((),range(4,9))
}


@dataclass(frozen=True)
class Point:
    shape: tuple
    k: int
    b: int
    dbm: int
    rho: float
    bs: int
    ris: int | None
    rear: bool

    @property
    def m(self):
        return self.shape[0]*self.shape[1]

    @property
    def power(self):
        return 10.**((self.dbm-30)/10.)

    @property
    def family(self):
        return (self.shape,self.k,self.b,self.ris is None,self.rear)

    def active(self,ids):
        return Scene(inputs(self.m,self.k,ids),self.shape,self.b,self.power,self.rho,
                     (self.bs,self.ris),self.rear)

    def contains(self,z):
        return (self.family==z.family and self.bs>=z.bs and
                (self.ris is None or self.ris>=z.ris))

    def vector(self):
        return [*self.shape,self.k,self.b,self.dbm,self.rho,self.bs,
                (-1 if self.ris is None else self.ris),int(self.rear)]


def setting(group,coordinate,scheme):
    c = coordinate
    if group=='range':
        limits = dict(zip(SWEEP,[(c,90),(c,45),(c,0),(c,None),(45,c),(0,c)]))[scheme]
    else:
        limits = STANDARD[scheme]
    aperture = group in ('array','rear-array')
    shape = (1,c) if aperture else (2,4) if group=='users' else (2,2)
    k = 3 if aperture else c if group=='users' else 2
    b = 0 if group in ('power0','rear-power') or aperture else 2
    power = c if group in ('power0','power2','rear-power') else 30
    weight = c if group=='weights'else 10
    return Point(shape,k,b,power,weight,*limits,group.startswith('rear-'))


def axes():
    for group,(figures,domain) in GROUPS.items():
        for coordinate in domain:
            for scheme in SWEEP if group=='range'else STANDARD:
                yield group,coordinate,scheme


@lru_cache(maxsize=1)
def layout():
    # Use one solve for identical settings. In particular, the 30 dBm
    # directional point reappears in the angle and weight experiments.
    names = {}
    unique = OrderedDict()
    for key in axes():
        z = setting(*key)
        if z not in unique:
            unique[z] = len(unique)
        names[key] = unique[z]
    return tuple(unique),names


def show():
    items,names = layout()
    print(len(items),'unique configurations')
    for group in GROUPS:
        print(group,[(c,[names[group,c,s]for s in (SWEEP if group=='range'else STANDARD)])
                     for c in GROUPS[group][1]])


if __name__=='__main__':
    show()
