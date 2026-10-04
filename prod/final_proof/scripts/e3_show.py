import json
for l in open('e3_rows.jsonl'):
  d=json.loads(l);r=d['rows'];print(d['R1'],d['k'],d['spread'],round(d['L']),'B0 %.3f cpl %.3f tot %.3f w1 %.4f at %s sec %s'%(r['B0']['W'],r['B1']['W']+r['B1c']['W'],r['total']['W'],r['w1_R1'],r['total']['at'],d['sec']))
