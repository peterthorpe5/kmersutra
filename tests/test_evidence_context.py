"""Regression checks for the Explorer's descriptive evidence layer."""

from __future__ import annotations

import re
import shutil
import subprocess
import unittest
from importlib.resources import files


class EvidenceContextTests(unittest.TestCase):
    """Exercise the real standalone engine with artificial labels."""

    @unittest.skipUnless(shutil.which("node"), "Node.js required for the offline engine")
    def test_review_signals(self) -> None:
        """Check count bounds, exclusions, rival names and unchanged primary calls."""
        source = files("kmersutra").joinpath("explorer.html").read_text(encoding="utf-8")
        match = re.search(r'<script id="engine">([\s\S]+?)</script>', source)
        self.assertIsNotNone(match)
        tests = r"""
const assert = require("node:assert/strict");
const p = {min_unique_kmers:5, allow_mixed_species:true};
const base = {name:"Genus one", genus:"genus", passed:true, report:false,
              n_unique_kmers:6, n_hits:11, n_fuzzy_hits:0, raw:"neighbour_lineage_evidence"};
const evaluate = (r, others=[], profile=p, floor=7) => {
  const rows = [{...base,...r},...others.map(x=>({...base,...x}))];
  const copy = JSON.parse(JSON.stringify(rows));
  reviewSignals({rows, floor},profile);
  rows.forEach((v,i)=>Object.entries(copy[i]).forEach(([k,x])=>assert.equal(v[k],x)));
  return rows[0];
};
assert.equal(evaluate({}).reviewOnly,true);
assert.equal(evaluate({},[],p,6).reviewOnly,false);
for(const x of [{background:true},{report:true},{n_fuzzy_hits:1},{genus:""},
                {passed:false},{n_hits:10},{raw:"observed_below_threshold"}])
    assert.equal(evaluate(x).reviewOnly,false);
assert.equal(evaluate({},[],{...p,allow_mixed_species:false}).reviewOnly,false);
assert.equal(evaluate({},[],{...p,min_unique_kmers:6}).reviewOnly,false);
const close = evaluate({}, [{name:"Genus two"}, {name:"Genus two"}, {name:"Genus three"}]);
assert.equal(close.rivals,2);
assert.equal(close.reviewOnly,false);
assert.equal(evaluate({}, [{name:"Genus two",passed:false}]).reviewOnly,true);
assert.equal(evaluate({}, [{name:"Genus two",genus:"other"}]).reviewOnly,true);
assert.equal(evaluate({expected:true}, [{clade:"b"}]).reviewOnly,true);
assert.equal(evaluate({}, [{report:true}]).reviewOnly,false);
const a={species:"Taxon one",mappedGenus:"taxon"};
const b={...a,name:"Different alias",genus:"different"};
assert.equal(evaluate(a,[b]).reviewOnly,true);
assert.equal(evaluate(a,[{...b,report:true}]).reviewOnly,false);
assert.equal(evaluate(a,[{...b,background:true}]).reviewOnly,false);
assert.equal(evaluate(a,[{...b,species:"Taxon two"}]).rivals,1);
for(const [hits,low,high,sparse] of [[6,0,0,true],[7,1,1,true],[11,1,5,false],[80,1,6,false]]){
  const x=evaluate({n_hits:hits});
  assert.deepEqual([x.repeatLow,x.repeatHigh,x.sparse],[low,high,sparse]);
}
const x=evaluate({repeatedMarkers:1});
assert.deepEqual([x.repeatLow,x.repeatHigh,x.repeatSource,x.sparse],[1,1,"companion",true]);
assert.throws(()=>evaluate({repeatedMarkers:6}),/Invalid repeated/);
assert.throws(()=>evaluate({n_hits:5}),/Invalid repeated/);
assert.equal(evaluate({n_unique_kmers:0,n_hits:0,passed:false}).sparse,false);
"""
        subprocess.run(["node", "-"], input=match[1] + tests, text=True, check=True, timeout=30)
