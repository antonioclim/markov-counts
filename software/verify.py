"""Reproduce the finite examples. All checks remain active with python -O."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import argparse, csv, hashlib, io, json, re

HERE = Path(__file__).resolve().parent
MANIFEST = 'SHA256SUMS.txt'

def require(test, reason):
    if not test:raise ValueError(reason)

def integrity(root):
    root=Path(root)
    require(root.is_dir() and not root.is_symlink(),'invalid root')
    paths=list(root.rglob('*'))
    require(all(not p.is_symlink() and (p.is_file() or p.is_dir()) for p in paths),
            'unexpected link or special file')
    files={p.relative_to(root).as_posix() for p in paths if p.is_file()}
    require(MANIFEST in files,'manifest missing')
    rows=(root/MANIFEST).read_text('utf-8').splitlines()
    require(rows,'empty manifest')
    expected={}
    for line in rows:
        digest,sep,name=line.partition('  ')
        require(sep and re.fullmatch('[a-f0-9]{64}',digest) and name and name not in expected
                and name!=MANIFEST,'invalid manifest entry')
        expected[name]=digest
    require(set(expected)==files-{MANIFEST},'manifest file set')
    require(len({x.casefold() for x in files})==len(files),'case collision')
    for rel,h in expected.items():
        require(hashlib.sha256((root/rel).read_bytes()).hexdigest()==h,'digest '+rel)
    return len(expected)

def reference(pairs):
    record = dict(pairs)
    require(len(record) == len(pairs), 'duplicate reference key')
    return record

def encode(x):
    return json.dumps(x,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+'\n'

def directory(raw):
    dest=Path(raw).absolute()
    require(not dest.is_symlink() and not dest.exists(),'destination must be new')
    require(dest.parent.is_dir(),'missing parent')
    require(not dest.resolve().is_relative_to(HERE),'choose a destination outside the software')
    return dest

def write_output(dest,report,rows):
    dest.mkdir()
    content={name+'.json':encode(item) for name,item in report.items()}
    for key,table in rows.items():
        buf=io.StringIO()
        csv.writer(buf,lineterminator='\n').writerows(table)
        content[key+'.csv']=buf.getvalue()
    sums=[]
    for name,value in sorted(content.items()):
        data=value.encode('utf-8')
        with (dest/name).open('xb') as f:f.write(data)
        sums.append(hashlib.sha256(data).hexdigest()+'  '+name+'\n')
    with (dest/MANIFEST).open('xb') as f:f.write(''.join(sums).encode('utf-8'))
    integrity(dest)

def verify(optional=False):
    integrity(HERE)
    sys.path.insert(0,str(HERE))
    from examples import run as examples
    from coding import run as coding
    from precision import run as precision
    from arithmetic import run as arithmetic
    modules={'coding':coding,'precision':precision,'arithmetic':arithmetic,'examples':examples}
    if optional:
        from certificates import run as certificates
        modules['certificates']=certificates
    report={}
    negatives={}
    for name,module in modules.items():
        actual=module.run()
        if name in ('coding','precision'):
            expected=json.loads((HERE/name/'expected/report.json').read_text('utf-8'),
                                object_pairs_hook=reference)
            require(encode(actual)==encode(expected),name+' reference mismatch')
        tests=module.negative_tests()
        require(type(tests) is list and tests and all(type(t) is str and t for t in tests)
                and len(set(tests))==len(tests),'test names '+name)
        report[name]=actual
        negatives[name]=tests
        print('PASS',name,'|',len(tests),'rejected cases')
    report['negative_tests']=negatives
    require(report['coding']['words']==3**7 and report['coding']['errors']==0,'coverage')
    row=next(x for x in report['examples']['lists'] if x['T']==5 and x['M']==1)
    require(row['tables']==report['coding']['tables'] and row['paths']==report['coding']['words'],'enumeration')
    rows={'decoder':[['label','message']+['n'+i+j for i in '123' for j in '123']]+coding.codebook_rows(),
          'factor':[['k','beta','h','F','limiting_exponent']+['A'+str(i) for i in range(1,9)]]+
                   [[v['k'],v['beta'],v['h'],v['factor'],v['exponent'],*v['A']] for v in report['precision']['grid']]}
    integrity(HERE)
    return report,rows

def main():
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument('--certificates',action='store_true',help='also verify the archived finite LP certificates')
    parser.add_argument('--output',metavar='NEW_DIRECTORY',help='save verified results outside this directory')
    args=parser.parse_args()
    dest=directory(args.output) if args.output is not None else None
    data,rows=verify(args.certificates)
    if dest is not None:write_output(dest,data,rows)
    print('PASS',sum(len(t) for t in data['negative_tests'].values()),'negative checks. All finite reference values match.')

if __name__=='__main__':
    try:main()
    except (ValueError,RuntimeError,ArithmeticError,OSError) as exc:raise SystemExit('FAIL '+str(exc))
