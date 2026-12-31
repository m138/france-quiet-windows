"""Indoor temperature of the sampled dwellings when window opening is judged by the building instead of the dwelling. Same dwellings, windows, thermal conditions and opening size as rooms_cut.py; only the sides that are opened from 23:00 to 07:00 differ.
Cases: open = all windows of the dwelling, shut = closed, n0 = only windows on sides below 50 dB, n5 = the same after a 5 dB reduction, one = the whole window area on one side (no cross-flow).
Added to the output: bmin = nighttime noise at the quietest façade of the building, with or without a window of the dwelling. usage: rooms_building.py CITY n outdir [var]"""
import os,sys
B=os.path.dirname(os.path.abspath(__file__))+'/'; s=open(B+'rooms_cut.py',encoding='utf-8').read()
def sub(a,b):
    global s; assert s.count(a)==1,(s.count(a),a[:60]); s=s.replace(a,b)
i,j=s.index("NS=['open','shut']"),s.index("\n# the sample is drawn"); s=s[:i]+"NS=['open','shut','n0','n5','one']"+s[j:]
sub("if k=='shut': return NO\\n","if k=='shut': return NO\\n        if k=='one': return AL[0],AL[1]*0\\n")
sub("r['open_h']=sum(","r['bmin']=np.nanmin(N,1); r['open_h']=sum(")
i=s.index("R.to_parquet("); s=s[:i]+"R.to_parquet(f'{O}/{CITY}_{var}.parquet'); print(CITY,i,len(R))\n"
exec(compile(s,B+'rooms_cut.py','exec'))
