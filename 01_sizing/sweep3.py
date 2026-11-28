import itertools, json, time
from multiprocessing import Pool
import sweep2 as s2
if __name__=="__main__":
    cfgs=list(itertools.product([16,18,20,24],[2,3,4,6],[105e-6,140e-6],[1.2e-3,2.0e-3],[0,2e-3,4e-3],[0]))
    cfgs=[c for c in cfgs if s2.make(c) is not None]; print(len(cfgs),"feasible",flush=True)
    with Pool(14) as p: res=[r for r in p.imap_unordered(s2.run,cfgs) if r]
    json.dump(res,open("sweep3_results.json","w")); print("done",len(res))
