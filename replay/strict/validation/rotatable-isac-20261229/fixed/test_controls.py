import copy
import unittest
from panels import *
from fixed_chart import chart
from fixed_ao import step,fields,bisect


def close(x,y):
    if isinstance(x,dict):
        need(x.keys()==y.keys(),'keys')
        for k,v in x.items():close(v,y[k])
    elif isinstance(x,list):
        for r,z in zip(x,y,strict=True):close(r,z)
    elif isinstance(x,float):
        np.testing.assert_allclose(x,y,atol=1e-9,rtol=1e-9)
    else:need(x==y,'exact recomputation')


class Terminal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report=read(HERE/'summary.json')
        cls.first=next(records(0))
        cls.limits=read(HERE.parent/'curves'/'limits.json')
        cls.refs=read(HERE.parent/'curves'/'readings.json')

    def test_every_field(self):
        groups=[];native=[];derivatives=[]
        retained=historical(HERE.parent)
        for section in range(4):
            block=list(records(section))
            stats=prepare(section,block)
            need(all(x['above']==0 for x in stats),'derivative error above 1e-6')
            for row in block:
                for lane in NAMES:
                    i=row['index'];z=row[lane]
                    if (lane,i)in retained:
                        self.assertEqual(z,retained.pop((lane,i)))
                    elif lane=='matlab':
                        self.assertEqual(z['source'],'native')
                    else:
                        self.assertEqual(z['source'],'original' if i<2 else 'vector')
            for j in range(5):
                k=section*5+j
                groups.append(summarize(k,block[j*100:j*100+100],self.limits,self.refs))
            native.append(read(HERE/f'witness-{section}.json'))
            # The largest finite-difference error and its index can depend
            # on the numerical libraries. Check the actual and saved gates.
            old=self.report['checks'][section]['derivatives']
            for entry in old:
                actual,fd,err=entry['values']
                self.assertTrue(0<=entry['worst']<500)
                self.assertLessEqual(err,1e-6)
                self.assertEqual(entry['above'],0)
                self.assertEqual(entry['max_scaled'],err)
                self.assertAlmostEqual(abs(actual-fd)/max(1.,abs(actual)),err,places=12)
            derivatives.append(old)
        self.assertFalse(retained)
        rebuilt=aggregate(groups,native,derivatives,self.limits,self.refs)
        close(self.report,rebuilt)

    def test_csv_and_figure(self):
        self.assertEqual((HERE/'comparisons.csv').read_bytes(),data_csv(self.report['scores']).encode())
        self.assertEqual((HERE/'power.svg').read_bytes(),chart(self.report).encode())
        for lane in NAMES:
            self.assertEqual(self.report[lane]['outer_passes'],sum(x[lane]['outer_passes']for x in self.report['settings']))

    def test_mutations(self):
        for kind in ('code','stop','power','scale','rate','step','mass','sinr','gain','length'):
            z=copy.deepcopy(self.first['python'])
            if kind=='code':
                z['history'][0][4]=7
            elif kind=='stop':z['full']=not z['full']
            elif kind=='step':z['history'][0][8]=-1.
            elif kind=='power':z['w'][0][0][0]+=3
            elif kind=='length':z['history'].pop()
            elif kind=='rate':z['rate']+=.001
            elif kind=='scale':z['iota']*=2
            elif kind=='mass':z['utility']+=1
            elif kind=='sinr':z['sinr'][0]+=1000.
            elif kind=='gain':z['nmse']+=.1
            with self.assertRaises(ValueError,msg=kind):
                physical(inputs(0),z)

    def test_qcqp(self):
        rng=np.random.default_rng(111)
        for m in range(4,9):
            spectrum=np.abs(rng.normal(size=(20,m)))+.1
            projected=rng.uniform(0.,2.,spectrum.shape)
            projected[0]=0.
            power=rng.uniform(.3,1.4,len(projected))
            nu,n=bisect(spectrum,projected,power)
            used=(projected/(spectrum+nu[:,None])**2).sum(1)
            self.assertTrue(np.all(used<=power+1e-12))
            self.assertLess(np.max(nu*abs(used-power)),1e-9)
            self.assertEqual((n[0],nu[0]),(0,0))
        h,s,t,p=inputs(0)
        w=decode(self.first['python'])
        H,S,T,P,W=[np.asarray([u])for u in (h,s,t,p,w)]
        metrics=fields(W,H,S,T)
        new,n,diagnostics=step(W,H,S,T,P,metrics,metrics[-1])
        self.assertEqual(w.shape,new[0].shape)
        self.assertLessEqual(diagnostics[0,0],p+1e-7)
        self.assertLessEqual(diagnostics[0,3],1e-10)


if __name__=='__main__':
    unittest.main()
