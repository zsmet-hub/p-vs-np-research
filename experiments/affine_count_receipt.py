"""Exact model count receipt; one positive count per explicitly supplied nonzero row."""
from collections import defaultdict
from affine_unsat_receipt import Plan,dot

class CountPlan(Plan):
    @staticmethod
    def count_join(left,right,rule):
        _,_,checks,split=rule
        by_group=defaultdict(list)
        for b,c in right.items():
            by_group[tuple(dot(b,y) for _,y in checks)].append((b,c))
        out=defaultdict(int)
        for a,v in left.items():
            for b,c in by_group.get(tuple(dot(a,x) for x,_ in checks),()):
                out[sum((dot(a,x)^dot(b,y))<<i for i,(x,y) in enumerate(split))]+=v*c
        return dict(out)

    def receipt(self):
        if self.trivial:return []
        tables=[]
        for k,(d,r,is_join) in enumerate(self.rules):
            if is_join:cur=self.count_join(tables[r[0]],tables[r[1]],r)
            else:
                base,f=self.leaf_counts[k]
                cur={i:base-(i==f) for i in range(1<<d) if base>1 or i!=f}
            tables.append(cur)
        return [sorted(t.items()) for t in tables]

    def verify_count(self,tables,expected):
        # Enforce canonical integer semantics, positive counts, no duplicate keys.
        if type(expected) is not int or expected<0 or expected>1<<self.n:
            return False
        if not isinstance(tables,list):return False
        if self.trivial:return tables==[] and expected==0
        if len(tables)!=len(self.rules):return False
        out=[]
        for k,(d,r,join) in enumerate(self.rules):
            table=tables[k]
            if not isinstance(table,list):return False
            cur={}
            max_count=1<<(len(self.nodes[k][0])-d)
            for cell in table:
                if not isinstance(cell,(tuple,list)) or len(cell)!=2:return False
                i,v=cell
                if (type(i) is not int or i<0 or i.bit_length()>d or i in cur
                        or type(v) is not int or v<=0 or v>max_count):
                    return False
                cur[i]=v
            if join:
                if cur!=self.count_join(out[r[0]],out[r[1]],r):return False
            else:
                base,f=self.leaf_counts[k]
                if len(cur)!=(1<<d)-(base==1 and f is not None):return False
                if any(v!=base-(i==f) for i,v in cur.items()):return False
            out.append(cur)
        return out[-1].get(0,0)==expected
