import pickle,json,sys
k=int(sys.argv[1]); mode=sys.argv[2]; pk=sys.argv[3]; out=sys.argv[4]
uu={'zero':'1','half':'w'}[mode]
D,cert=pickle.load(open(pk,'rb'))
entries=[[i,list(b),[[[e,0],c] for e,c in enumerate(poly) if c]] for (i,b),poly in sorted(cert.items()) if any(poly)]
json.dump({'k':k,'u':uu,'q':'w^2','target_multiplier':[[[e,0],c] for e,c in enumerate(D) if c],
 'description':f'P_1..P_{2*k} for identity (6.4) with k={k} at u={uu} (v={"0" if mode=="zero" else "1/2"}): sum_i T_i P_i = D_{k}(w) * target',
 'entries':entries},open(out,'w'),separators=(',',':'))
