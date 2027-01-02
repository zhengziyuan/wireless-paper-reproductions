"""Physical inputs independent of plot coordinates and stored case lists."""
from dataclasses import dataclass
from dyadic import number, require

# Controls are stored as integer multiples of the reciprocal of this scale.
Q = 1 << 52

@dataclass(frozen=True)
class Setting:
    db: int
    cents: int
    latitude: int = 0
    rows: int = 0

    def name(self):
        require(self.db in (0,20) and 1 <= self.cents <= 12, 'sweep')
        if self.latitude:
            require(self.latitude in (1250,2500) and self.rows in (4,6), 'single')
            return 'S%03d' % (48*int(self.db == 20)+4*(self.cents-1)+
                              2*int(self.latitude==2500)+int(self.rows==4))
        require(self.rows==0, 'multi')
        return 'M%03d' % ((35 if self.db==20 else 55)+self.cents-1)

    def power(self):
        return 150 if self.latitude else 50

    def limit(self):
        return number(self.cents,100)

    def links(self):
        from physical import spacecraft
        if self.latitude:
            return [spacecraft(self.db,self.latitude,self.rows,48//self.rows)]
        return [spacecraft(self.db,lat,4,4) for lat in (-2500,0,2500)]


def pairs():
    for db in (0,20):
        for lat in (1250,2500):
            for rows in (4,6):
                for cents in range(1,13):
                    yield Setting(db,cents),Setting(db,cents,lat,rows)
