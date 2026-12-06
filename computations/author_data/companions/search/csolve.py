import subprocess,os,tempfile
def write_sup(S,path):
    with open(path,'w') as f:
        for i,b in S: f.write(f"{i} {' '.join(map(str,b))}\n")
def csolve(k,supfile,w,u,p):
    out=subprocess.run(['./ech',str(k),'0','0','0',str(w),str(u),str(p),supfile],capture_output=True,text=True).stdout
    if out.startswith('NOSOL'): return None
    sol={}
    for l in out.split('\n'):
        if l:
            x=list(map(int,l.split())); sol[(x[0],tuple(x[1:-1]))]=x[-1]
    return sol
def read_sol(path):
    S=[]
    for l in open(path):
        x=list(map(int,l.split())); S.append((x[0],tuple(x[1:-1])))
    return S
def read_sup(path):
    S=[]
    for l in open(path):
        x=list(map(int,l.split())); S.append((x[0],tuple(x[1:])))
    return S
