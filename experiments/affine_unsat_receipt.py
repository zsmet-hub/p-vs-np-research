"""Exact binary branch-interface UNSAT receipts for explicit CNF and XOR."""
class Frame:
    def __init__(self, values=()):
        self.p={}
        self.b=[]
        for v in values:self.put(v)
    def __len__(self):return len(self.b)
    def reduce(self,v):
        x=0
        for j in sorted(self.p,reverse=True):
            if (v>>j)&1:
                a,b=self.p[j];v^=a;x^=b
        return v,x
    def coords(self,v):
        u,x=self.reduce(v)
        if u:raise ValueError("outside span")
        return x
    def put(self,v):
        u,x=self.reduce(v)
        if u:
            self.p[u.bit_length()-1]=(u,x^(1<<len(self.b)))
            self.b.append(v)
        return not u,x

def unpack(v,b):
    r=0
    for i,a in enumerate(b):
        if (v>>i)&1:r^=a
    return r

def dot(v,w):return (v&w).bit_count()&1

def image_kernel(vs,b=0):
    F=Frame(); ids=[]; K=[]
    for i,v in enumerate(vs):
        dep,c=F.put(v)
        if dep:K.append((1<<i)^unpack(c,ids))
        else:ids.append(1<<i)
    rem,c=F.reduce(b)
    return (None if rem else unpack(c,ids)),K

def meet(A,B):
    h=len(A); mask=(1<<h)-1
    _,ker=image_kernel([*A.b,*B.b])
    return Frame(unpack(k&mask,A.b) for k in ker)

class Plan:
    def __init__(self,n,rows,rhs,clauses,tree):
        valid_int=lambda v,u:type(v) is int and 0<=v<1<<u
        if type(n) is not int or n<0 or not valid_int(rhs,len(rows)):raise ValueError("bad input")
        if any(not valid_int(a,n) for a in rows):raise ValueError("matrix row")
        if any(type(i) is not int or not 0<=i<n or type(s) is not int or s not in (0,1)
               for C in clauses for i,s in C):raise ValueError("literal")
        cols=[sum(((r>>i)&1)<<j for j,r in enumerate(rows)) for i in range(n)]
        shift,ker=image_kernel(cols,rhs)
        self.n=n
        self.trivial=shift is None or any(not C for C in clauses)
        self.nodes=[]
        if self.trivial:return
        G=[sum(((r>>i)&1)<<j for j,r in enumerate(ker)) for i in range(n)]
        touched={i for C in clauses for i,_ in C}
        leaves=[(Frame(G[i] for i,_ in C),C) for C in clauses]
        leaves +=[(Frame([G[i]]),None) for i in range(n) if i not in touched]
        if not leaves:leaves=[(Frame(),None)]
        # A parenthesized binary tree, checked against the exact leaf inventory.
        # Iterative postorder; every internal node must use two new subtrees.
        if not isinstance(tree,list) or len(tree)!=2*len(leaves)-1:raise ValueError("tree size")
        seen=set();stack=[]
        for item in tree:
            if item is None:
                if len(stack)<2:raise ValueError("binary tree")
                r=stack.pop();l=stack.pop();U=Frame(self.nodes[l][0].b+self.nodes[r][0].b)
                self.nodes.append([U,l,r,None])
            elif type(item) is int and 0<=item<len(leaves) and item not in seen:
                seen.add(item);U,C=leaves[item];self.nodes.append([U,None,None,C])
            else:raise ValueError("leaf")
            stack.append(len(self.nodes)-1)
        if len(seen)!=len(leaves) or len(stack)!=1:raise ValueError("topology")
        outs={len(self.nodes)-1:Frame()}
        self.rules=[None]*len(self.nodes)
        self.leaf_counts={}
        for k in range(len(self.nodes)-1,-1,-1):
            U,l,r,C=self.nodes[k];O=outs.pop(k);D=meet(U,O)
            if l is None:
                forbidden=None
                if C is not None:
                    # Check whether all falsifying literal values describe a unique functional.
                    cr=[U.coords(G[i]) for i,_ in C]
                    bits=sum((1^s^((shift>>i)&1))<<j for j,(i,s) in enumerate(C))
                    f,_=image_kernel([sum(((x>>i)&1)<<j for j,x in enumerate(cr))
                                       for i in range(len(U))],bits)
                    if f is not None:forbidden=sum(dot(f,U.coords(v))<<i for i,v in enumerate(D.b))
                self.leaf_counts[k]=(1<<(len(U)-len(D)),forbidden)
                self.rules[k]=(len(D),forbidden if len(D)==len(U) else None,None)
            else:
                L=self.nodes[l][0];R=self.nodes[r][0]
                OL=Frame(O.b+R.b);OR=Frame(O.b+L.b);outs[l]=OL;outs[r]=OR
                DL=meet(L,OL);DR=meet(R,OR);I=meet(L,R)
                checks=[(DL.coords(v),DR.coords(v)) for v in I.b]
                def cut(v):
                    # Solve v = l+r using a single coefficient-space elimination.
                    z,_=image_kernel(L.b+R.b,v)
                    if z is None:raise ValueError("decomposition")
                    return DL.coords(unpack(z,L.b)),DR.coords(unpack(z>>len(L),R.b))
                self.rules[k]=(len(D),(l,r,checks,[cut(v) for v in D.b]),True)
    @staticmethod
    def join(lr,rr,rule):
        _,_,checks,split=rule
        ans=set()
        for a in lr:
            for b in rr:
                if any(dot(a,x)!=dot(b,y) for x,y in checks):continue
                ans.add(sum((dot(a,x)^dot(b,y))<<i for i,(x,y) in enumerate(split)))
        return ans
    def exact(self):
        if self.trivial:return []
        out=[]
        for d,r,is_join in self.rules:
            if is_join:s=self.join(out[r[0]],out[r[1]],r)
            else:s=set(range(1<<d)) if r is None else set(range(1<<d))-{r}
            out.append(s)
        return out
    def verify(self,rows):
        if not isinstance(rows,list):return False
        if self.trivial:return rows==[]
        if len(rows)!=len(self.rules) or rows[-1]:return False
        data=[]
        for k,(d,r,is_join) in enumerate(self.rules):
            v=rows[k]
            if not isinstance(v,list) or any(type(i) is not int or i<0 or i.bit_length()>d for i in v):return False
            s=set(v)
            if len(s)!=len(v):return False
            if is_join:
                if not self.join(data[r[0]],data[r[1]],r)<=s:return False
            elif len(s)-(r is not None and r in s)!=(1<<d)-(r is not None):return False
            data.append(s)
        return True
