"""Versioned Igor history replay for provenance, never a physical admission gate.

Only observed voltage snapshots seed the graph. Stored K arrays are comparison
targets, never inverted to manufacture a calibration input. Copies preserve
their historical value; later edits create new versions. Unsupported edits and
noninvertible smoothing cannot be silently undone.
"""
from __future__ import annotations
import ast
from dataclasses import dataclass, field
import re
import numpy as np
from scipy import signal, stats

NUM = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?'
NAME = r"(?:root:)?[A-Za-z_][A-Za-z_0-9:]*"


def boxcar(values, width, *, even=False, end=0, passes=1):
    """Igor /B window convention, with explicitly recorded endpoint policy."""
    values = np.asarray(values, float)
    if width < 2: return values.copy()
    if width % 2 == 0 and not even: width += 1
    modes = {0:'reflect', 1:'wrap', 2:'constant', 3:'edge'}
    if end not in modes or width > len(values): raise ValueError('Unsupported smoothing window/end mode')
    result = values.copy()
    for _ in range(passes):
        padded = np.pad(result, (width//2, (width-1)//2), mode=modes[end])
        result = signal.convolve(padded, np.ones(width)/width, mode='valid', method='direct')
    return result


def smooth(values, meta):
    if meta.get('InferredEffectiveBoxcar'):
        return boxcar(values,7,end=meta['End'],passes=10)
    if meta['Algorithm']=='BOXCAR':
        return boxcar(values,meta['Num'],even=meta['Even'],end=meta['End'],passes=meta['Passes'])
    # The original binomial kernel is an explicit candidate. Igor >=6 can use
    # a different multipass-box implementation for num>=50. That uncertainty
    # is retained in metadata, even if this candidate reproduces the snapshot.
    width = 2*meta['Num']+1
    if width > len(values): raise ValueError('Binomial candidate longer than waveform')
    kernel = stats.binom.pmf(np.arange(width),2*meta['Num'],.5)
    mode = {0:'reflect',1:'wrap',2:'constant',3:'edge'}[meta['End']]
    return signal.convolve(np.pad(values,(meta['Num'],meta['Num']),mode=mode),kernel,mode='valid')


def evaluate(expression, values):
    tree=ast.parse(expression.replace('^','**'),mode='eval')
    ops={ast.Add:np.add,ast.Sub:np.subtract,ast.Mult:np.multiply,ast.Div:np.divide,ast.Pow:np.power}
    def visit(n):
        if isinstance(n,ast.Expression): return visit(n.body)
        if isinstance(n,ast.Constant) and type(n.value) in (int,float): return n.value
        if isinstance(n,ast.Name) and n.id in values: return values[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
            return visit(n.operand)*(-1 if isinstance(n.op,ast.USub) else 1)
        if isinstance(n,ast.BinOp) and type(n.op) in ops: return ops[type(n.op)](visit(n.left),visit(n.right))
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='exp' and len(n.args)==1:
            return np.exp(visit(n.args[0]))
        raise ValueError('Unresolved or unsupported expression syntax')
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        value=np.asarray(visit(tree),float)
    if not np.isfinite(value).all(): raise ValueError('Nonfinite expression output')
    return value


@dataclass
class Node:
    kind: str
    name: str
    line: int
    command: str
    parents: list[int]=field(default_factory=list)
    meta: dict=field(default_factory=dict)
    value: np.ndarray | None=None
    origins: set[str]=field(default_factory=set)
    error: str=''


class Journal:
    def __init__(self,history):
        self.nodes=[];self.symbols={};self.events=[];self.decay_fits=[];self.observations={}
        self.folder='';self.import_file='';self._background_point=None;self._parse(history)

    def use_inferred_smooth100_box7x10(self):
        """Explicit audit candidate identified on one wave, checked on others.

        This is not a general Igor implementation or a production default.
        It changes no coefficient, calibration input gain, or recorded order.
        """
        for n in self.nodes:
            if n.kind=='SMOOTH' and n.meta['Algorithm']=='BINOMIAL_ORIGINAL_CANDIDATE' and n.meta['Num']==100:
                n.meta['InferredEffectiveBoxcar']=dict(Width=7,Passes=10,Identification='Control_240502_DH10Hz30_repeat1')

    def canon(self,name):
        name=name.strip().strip("'\"")
        if name.startswith('root:'):return name[5:]
        return self.folder+name

    def add(self,kind,name,line,command,parents=(),**meta):
        i=len(self.nodes);self.nodes.append(Node(kind,name,line,command,list(parents),meta))
        self.symbols[name]=i;self.events.append(dict(NodeID=i,Kind=kind,Name=name,Line=line,Command=command))
        return i

    def get(self,name,line=0):
        if name not in self.symbols:self.add('READ',name,line,'UNRECORDED_INPUT_STATE',ImportName=name,ImportFile='')
        return self.symbols[name]

    def _parse(self,history):
        for line,original in enumerate(history.splitlines(),1):
            text=original.lstrip(' \t\r\ufeff�')
            load=re.search(r'Igor text load from "([^"]+)"',text)
            if load:self.import_file=load[1]
            point=re.search(r'Subtract background value at point number\s+(\d+)',text)
            if point:self._background_point=int(point[1])
            if text.startswith('waves:'):
                for name in text[6:].split(','):
                    name=self.canon(name)
                    self.add('READ',name,line,text,ImportName=name,ImportFile=self.import_file)
                continue
            for cmd in text.split(';'):
                cmd=cmd.strip()
                if not cmd:continue
                if cmd.lower().startswith('fit_') and '=' in cmd:
                    self.decay_fits.append(dict(Line=line,Command=cmd,Role='CURVE_FIT_OUTPUT_NOT_SENSOR_CALIBRATION'))
                    continue
                m=re.match(r'SetDataFolder\s+(.+)$',cmd,re.I)
                if m:
                    self.folder=m[1].strip().removeprefix('root:').strip(':')
                    if self.folder=='root':self.folder=''
                    if self.folder:self.folder+=':'
                    continue
                m=re.match(r'Rename(?:/[^ ]+)?\s+([^,]+),\s*(.+)$',cmd,re.I)
                if m:
                    old,new=map(self.canon,m.groups());i=self.get(old,line)
                    self.symbols.pop(old,None);self.symbols[new]=i
                    self.events.append(dict(NodeID=i,Kind='RENAME',Name=new,Line=line,Command=cmd));continue
                m=re.match(r'MoveWave\s+([^,]+),\s*(.+)$',cmd,re.I)
                if m:
                    old=self.canon(m[1]);dest=m[2].strip().removeprefix('root:')
                    if dest.endswith(':'):dest+=old.split(':')[-1]
                    i=self.get(old,line);self.symbols.pop(old,None);self.symbols[dest]=i
                    self.events.append(dict(NodeID=i,Kind='MOVE',Name=dest,Line=line,Command=cmd));continue
                m=re.match(r'Duplicate([^ ]*)\s+([^,]+),\s*(.+)$',cmd,re.I)
                if m:
                    src,dst=self.canon(m[2]),self.canon(m[3]);parent=self.get(src,line)
                    kind='UNSUPPORTED' if re.search(r'/R|/S|/D',m[1],re.I) else 'COPY'
                    self.add(kind,dst,line,cmd,[parent]);continue
                m=re.match(rf'({NAME})\s*([+*/-])=\s*({NUM})\s*$',cmd)
                if m:
                    name=self.canon(m[1]);parent=self.get(name,line);value=float(m[3]);op=m[2]
                    if op=='/' and value==0:self.add('UNSUPPORTED',name,line,cmd,[parent]);continue
                    a,b=({'*':(value,0),'/':(1/value if value else np.nan,0),'+':(1,value),'-':(1,-value)})[op]
                    extra={}
                    if op=='-' and self._background_point is not None:
                        extra=dict(BackgroundPoint=self._background_point,PrintedBackground=m[3])
                        self._background_point=None
                    self.add('AFFINE',name,line,cmd,[parent],Gain=a,Offset=b,**extra);continue
                m=re.match(r'Smooth([^ ]*)\s+(\d+)\s*,\s*(.+)$',cmd,re.I)
                if m:
                    flags=m[1].upper();num=int(m[2]);isbox=bool(re.search(r'/B(?:=|/|$)',flags))
                    end=re.search(r'/E=(\d+)',flags);passes=re.search(r'/B=(\d+)',flags)
                    meta=dict(Algorithm='BOXCAR' if isbox else 'BINOMIAL_ORIGINAL_CANDIDATE',Num=num,
                              Even='/EVEN' in flags,End=int(end[1]) if end else 0,
                              Passes=int(passes[1]) if passes else 1,
                              RuntimeVariantUnresolved=not isbox and num>=50)
                    for name in m[3].split(','):
                        name=self.canon(name);parent=self.get(name,line)
                        self.add('SMOOTH',name,line,cmd,[parent],**meta)
                    continue
                m=re.match(rf'({NAME})(\[[^\]]+\])?\s*=\s*(.+)$',cmd)
                if m:
                    name=self.canon(m[1]);base=name.split(':')[-1]
                    if base.startswith(('W_','V_')) or (name not in self.symbols and not base.startswith('K_') and not base.endswith('_K')):continue
                    if m[2]:self.add('UNSUPPORTED',name,line,cmd,[self.get(name,line)]);continue
                    expression=m[3].replace("'",'').replace('"','');refs={}
                    def replace(match):
                        token=match[0]
                        if token=='exp':return token
                        key=self.canon(token)
                        if key not in refs:refs[key]=self.get(key,line)
                        return 'v'+str(list(refs).index(key))
                    normalized=re.sub(rf'(?<![A-Za-z_0-9]){NAME}',replace,expression)
                    # Recorded self-scaling is an affine edit even when the
                    # operator was written as w=w/10 rather than w/=10.
                    selfscale=re.fullmatch(rf'v0\s*([*/+-])\s*({NUM})',normalized)
                    if list(refs)==[name] and selfscale:
                        op,literal=selfscale.groups();v=float(literal)
                        if op!='/' or v!=0:
                            a,b={'*':(v,0),'/':(1/v if v else np.nan,0),'+':(1,v),'-':(1,-v)}[op]
                            self.add('AFFINE',name,line,cmd,refs.values(),Gain=a,Offset=b);continue
                    self.add('EXPR',name,line,cmd,refs.values(),Expression=m[3],NormalizedExpression=normalized,
                             InputNames=list(refs),SensorCalibration=base.startswith('K_') and any(k.split(':')[-1].endswith('_K') for k in refs))
                    continue
                # Unknown mutations are barriers to backwards reconstruction.
                if re.match(r'(?:FilterFIR|FilterIIR|Resample|Redimension|Differentiate|Integrate)\b',cmd,re.I):
                    for name in list(self.symbols):
                        if re.search(r'(?<!\w)'+re.escape(name)+r'(?!\w)',cmd):
                            self.add('UNSUPPORTED',name,line,cmd,[self.symbols[name]])

    def ancestors(self,node):
        seen=set();stack=[node]
        while stack:
            i=stack.pop()
            if i not in seen:seen.add(i);stack.extend(self.nodes[i].parents)
        return sorted(seen)

    def anchor(self,waves):
        observed_leaves={}
        for full in waves:observed_leaves.setdefault(full.split(':')[-1],[]).append(full)
        for full,array in waves.items():
            name=full.removeprefix('root:');array=np.asarray(array)
            self.observations[name]=array
            relocated=False
            if name not in self.symbols:
                leaf=name.split(':')[-1]
                candidates=[s for s in self.symbols if s.split(':')[-1]==leaf]
                if len(candidates)==1 and len(observed_leaves[leaf])==1:
                    name=candidates[0];relocated=True
            if name not in self.symbols or array.ndim!=1 or not len(array) or not np.issubdtype(array.dtype,np.number):continue
            node=self.symbols[name];base=name.split(':')[-1]
            if base.startswith(('K_','fit_')):continue
            if any(self.nodes[i].meta.get('SensorCalibration') for i in self.ancestors(node)):continue
            self.nodes[node].value=array.astype(float);self.nodes[node].origins.add('READ_FINAL_PXP:'+full)
            if relocated:self.nodes[node].origins.add('INFER_UNRECORDED_FOLDER_RELOCATION:'+full+'->'+name)

    def seed(self,node,array,origin):
        if self.nodes[node].value is not None:raise ValueError('Cannot overwrite observed voltage state')
        self.nodes[node].value=np.asarray(array,float);self.nodes[node].origins.add(origin)

    def solve(self, *, point_zero=False):
        for _ in range(5):
            changes=0
            for i in reversed(range(len(self.nodes))):
                n=self.nodes[i]
                if n.value is None or len(n.parents)!=1:continue
                parent=self.nodes[n.parents[0]]
                if parent.value is None and n.kind in {'COPY','AFFINE'}:
                    if point_zero and 'BackgroundPoint' in n.meta:continue
                    gain=n.meta.get('Gain',1.)
                    if gain==0:continue
                    parent.value=(n.value-n.meta.get('Offset',0.))/gain
                    parent.origins=n.origins|{f'INFER_INVERSE_RECORDED_{n.kind}:L{n.line}'};changes+=1
            for i,n in enumerate(self.nodes):
                if n.value is not None or n.kind in {'READ','UNSUPPORTED'}:continue
                parents=[self.nodes[j] for j in n.parents]
                if not parents or any(p.value is None for p in parents):continue
                try:
                    if n.kind=='COPY':value=parents[0].value.copy()
                    elif n.kind=='AFFINE':
                        offset=n.meta['Offset']
                        if point_zero and 'BackgroundPoint' in n.meta:
                            point=n.meta['BackgroundPoint']
                            if point>=len(parents[0].value):raise ValueError('Recorded background point outside waveform')
                            literal=n.meta['PrintedBackground'];printed=float(literal)
                            mantissa,_,exponent=literal.lower().partition('e')
                            decimals=len(mantissa.split('.')[1]) if '.' in mantissa else 0
                            quantum=10.**((int(exponent) if exponent else 0)-decimals)
                            actual=float(parents[0].value[point])
                            tolerance=.5*quantum if printed else 1e-10
                            if abs(actual-printed)>tolerance+1e-8*abs(printed):
                                raise ValueError(f'Acquisition sample {actual:.12g} conflicts with printed background {printed:.12g}; rounding half-width {tolerance:.12g}')
                            offset=-actual;n.meta['ReconstructedPointOffset']=offset
                        value=n.meta['Gain']*parents[0].value+offset
                    elif n.kind=='SMOOTH':value=smooth(parents[0].value,n.meta)
                    elif n.kind=='EXPR':value=evaluate(n.meta['NormalizedExpression'],{'v'+str(k):p.value for k,p in enumerate(parents)})
                    else:continue
                    observed=self.observations.get(n.name)
                    if observed is not None and observed.dtype==np.float32:value=np.asarray(value,np.float32).astype(float)
                    if np.asarray(value).ndim!=1:raise ValueError('Non-wave expression result')
                    n.value=value;n.origins=set().union(*(p.origins for p in parents));changes+=1
                except (ValueError,TypeError,SyntaxError,FloatingPointError,KeyError) as exc:n.error=str(exc)
            if not changes:break

    def reconstruct(self,name):
        name=name.removeprefix('root:')
        if name not in self.symbols:return dict(Status='NO_RECORDED_OUTPUT',Values=None,CalibrationEvents=[])
        node=self.symbols[name];anc=self.ancestors(node)
        cals=[dict(NodeID=i,Line=self.nodes[i].line,Command=self.nodes[i].command,**self.nodes[i].meta)
              for i in anc if self.nodes[i].meta.get('SensorCalibration')]
        n=self.nodes[node]
        return dict(Status='RECONSTRUCTED_CANDIDATE' if n.value is not None else 'INPUT_STATE_UNRESOLVED',
                    Values=n.value,CalibrationEvents=cals,FinalNode=node,AncestorNodes=anc,
                    Origins=sorted(n.origins),Errors=[dict(NodeID=i,Line=self.nodes[i].line,Error=self.nodes[i].error)
                                                  for i in anc if self.nodes[i].error])
