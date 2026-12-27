"""Fixed-clock measurements of every visit. Keep invalid cycles and both flux estimates."""
from collections import defaultdict
import numpy as np
from .archive import CONTROLS, RESULTS, rows, write
from .controls import references
from .inventory import contents,packages
from .orbits import path
from .pulse import load,events,fast
from scripts.search.selection6 import lens_search as ls


class Visits:
    def __init__(self,n):
        self.n = n
        self.info,self.peaks = contents(n)
        self.curves = {}
        self.scaling = {}
        for p in packages(n):
            for meta,data in load(p,n):
                s = meta["section"]
                if meta["status"]!="usable":
                    continue
                scale = self.info[s][0]["scales"]
                for z in scale:
                    self.scaling[s,"pdc",z["width"]] = z["scale"]
                    if z.get("sap_scale"):
                        self.scaling[s,"sap",z["width"]] = z["sap_scale"]
                self.curves[s] = data
                for k in ("pdc","sap"):
                    data[k] = data[k]/np.median(data[k])-1.
        self.memo = {}

    def height(self,s,c,w,band):
        key = (s,c,w,band)
        if key in self.memo:
            return self.memo[key]
        d = self.curves[s]
        t,y = d["time"],d[band]
        cad = self.info[s][0]["cadence_days"]
        if (s,band,w) not in self.scaling:
            z = fast.scan(t,y,np.arange(t[0]+1,t[-1]-1,cad),w,cad)
            self.scaling[s,band,w] = max(1.,fast.robust_sigma(z))
        m = events.measure(t,y,c,w,cad,self.scaling[s,band,w])
        self.memo[key] = m
        return m

    def visit(self,c,w):
        r = dict(bkjd=c,status="unobserved")
        for s,d in self.curves.items():
            t = d["time"]
            if not t[0]<=c<=t[-1]:
                continue
            r.update(sector=s,nearest_h=24*min(abs(t-c)))
            if c<t[0]+1 or c>=t[-1]-1:
                return dict(r,status="edge")
            fit = self.height(s,c,w,"pdc")
            if not fit:
                return dict(r,status="gap")
            a = self.height(s,c,w,"sap")
            return dict(r,status="measured",ppm=fit["amplitude_ppm"],error=fit["error_ppm"],
                        z=fit["z"],sap_ppm=a["amplitude_ppm"],sap_err=a["error_ppm"],
                        sap_z=a["z"],samples=fit["samples"],reduced=fit["reduced"])
        return r

    def track(self,key,p,c,w,sign=1,expected=None):
        # Use the nearest predeclared width and its empirical noise calibration.
        width = fast.DURATIONS[np.argmin(abs(np.log(fast.DURATIONS/w)))]
        tmin = min(d["time"][0] for d in self.curves.values())
        tmax = max(d["time"][-1] for d in self.curves.values())
        q = dict(number=self.n,test=key,period=p,epoch=c,input_width=w,width=width,
                 sign=sign,expected=expected)
        v = [dict(number=self.n,test=key,cycle=k,**self.visit(c+k*p,width)) for k in range(
             int(np.ceil((tmin-c)/p)),int(np.floor((tmax-c)/p))+1)]
        q["cycles"] = len(v)
        for band in ("pdc","sap"):
            values = [r if band=="pdc" else dict(r,ppm=r["sap_ppm"],error=r["sap_err"])
                      for r in v if r["status"]=="measured"]
            score = ls.heights(values,sign)
            if len(values)>=2:
                subset = sorted(values,key=lambda r:-sign*r["ppm"]/r["error"])[1:]
                a = ls.heights(subset,sign)
                score.update(drop_ppm=a["ppm"],drop_error=a["error"])
            if expected:
                score["missing"] = sum(expected>=5*r["error"] and sign*r["ppm"]<2*r["error"]
                                       for r in values)
            prefix = "" if band=="pdc" else "sap_"
            q.update({prefix+k:x for k,x in score.items()})
        return q,v


def forecast(solution,draw):
    with np.load(path(solution)) as d:
        p,c,w,m = [float(d[k][draw]) for k in ("period","t0","duration","amplitude_wd")]
        if d["usable_nsbh"][draw]:
            m = float(d["amplitude_point"][draw])
        return p,c,w,1.e6*m


def known():
    summary,visits = [],[]
    for n,p,c,count in references():
        star = Visits(n)
        cases = [("published",p,c,.2 if n==3342467 else .8,1)]
        if n==3342467:
            cases.append(("occultation",p,c+.5*p+.827,.2,-1))
        if n==8145411:
            cases += [("double_period",2*p,c,.8,1),("shorter_width",p,c,.5,1),
                      ("shorter_double",2*p,c,.5,1)]
        for key,period,epoch,w,sign in cases:
            r,v = star.track(key,period,epoch,w,sign)
            summary.append(r)
            visits.extend(v)
    # A prior candidate clock from the sibling project's earlier_panel.csv, row k6.up.
    r,v = Visits(7190639).track("prior_k6",611.5415646756915,-1978.0614658103527+2167,1.)
    summary.append(r)
    visits.extend(v)
    write(RESULTS/"pilot/stacks.csv",summary)
    write(RESULTS/"pilot/visits.csv",visits)
    for r in summary:
        print(r["number"],r["test"],r["measured"],
              [round(r.get(k,0),2) for k in ("ppm","error","z","drop1","sap_z")])


if __name__=="__main__":
    known()
