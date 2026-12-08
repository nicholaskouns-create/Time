// Real E47 NodeClock state, cryptographically signed and replay-checked.
// Requires Node 22. Each repo independently verifies with its configured public key.
import {NodeClock} from '../engine/sim.js';
import {generateKeyPairSync,sign,verify,createHash,randomUUID} from 'node:crypto';
import {readFileSync,writeFileSync,existsSync} from 'node:fs';
import {fromDouble,parse as parseFraction,str as fractionText} from '../engine/rational-pi.js';
// v1 is deliberately flat. Match FlowShield's Python verifier without changing
// the signed bytes of existing well-formed v1 receipts.
const textFields=['schema','repository','commit','run','action','nonce','previous','clock_id','observed_at_utc'];
const numberFields=['tau','coordinate_t','phase_time','lapse'];
function stable(x) {
 const keys=Object.keys(x).sort();
 if(keys.length!==textFields.length+numberFields.length ||
    !textFields.every(k=>Object.hasOwn(x,k)&&typeof x[k]==='string'&&x[k].isWellFormed()) ||
    !numberFields.every(k=>Object.hasOwn(x,k)&&Number.isFinite(x[k])&&(!Number.isInteger(x[k])||Number.isSafeInteger(x[k]))))
  throw Error('invalid clock receipt encoding');
 return JSON.stringify(x,keys);
}
const sha=x=>createHash('sha256').update(x).digest('hex');
export function issue({repository,commit,run,action,privateKey,clock=new NodeClock(),coordinateDt=1,nonce=randomUUID(),previous='0'.repeat(64)}){
 if(!repository||!commit||!run||!action||!privateKey||!(coordinateDt>0))throw Error('missing binding');
 clock.advance(coordinateDt);
 const state=clock.state();
 const body={schema:'e47-signed-tick-v1',repository,commit,run,action,nonce,previous,
  clock_id:'E47-NodeClock',tau:state.tau,coordinate_t:state.t,phase_time:state.phaseTime,
  lapse:state.lapse,observed_at_utc:new Date().toISOString()};
 const digest=sha(stable(body));
 return {...body,digest,signature:sign(null,Buffer.from(digest,'hex'),privateKey).toString('base64')};
}
export function check(receipt,{publicKey,repository,commit,run,action,seen=new Set(),maxAgeMs=300000,now=Date.now()}){
 if(!receipt||receipt.schema!=='e47-signed-tick-v1'||receipt.repository!==repository||receipt.commit!==commit||receipt.run!==run||receipt.action!==action)throw Error('scope mismatch');
 const {digest,signature,...body}=receipt;
 if(!Number.isFinite(body.tau)||body.tau<0||!Number.isFinite(body.phase_time)||!Number.isFinite(body.lapse))throw Error('invalid clock');
 const time=Date.parse(body.observed_at_utc);
 if(!Number.isFinite(time)||Math.abs(now-time)>maxAgeMs)throw Error('expired clock receipt');
 if(seen.has(body.nonce))throw Error('replay');
 if(sha(stable(body))!==digest||!verify(null,Buffer.from(digest,'hex'),publicKey,Buffer.from(signature,'base64')))throw Error('signature invalid');
 seen.add(body.nonce);return true;
}
export function keys(){return generateKeyPairSync('ed25519');}

// v2 carries tau, coordinate_t, phase_time and lapse as exact reduced fractions
// "p/q" (every double is exactly p/2^k), and every text field is printable ASCII.
// The signed bytes are then the same in every language: no number formatting is
// involved, so a Python verifier using json.dumps(sort_keys=True,
// separators=(',',':')) reproduces the digest for any magnitude (v1 differs at
// 1e-7, which JavaScript writes as 1e-7 and Python as 1e-07). v1 is unchanged.
const FRACTION=/^-?(0|[1-9][0-9]*)\/[1-9][0-9]*$/;
const printable=s=>typeof s==='string'&&/^[\x20-\x7e]*$/.test(s);
function reduced(s){if(typeof s!=='string'||!FRACTION.test(s))return false;try{return fractionText(parseFraction(s))===s}catch{return false}}
function stable2(x){
 const keys=Object.keys(x).sort();
 if(keys.length!==textFields.length+numberFields.length||
    !textFields.every(k=>Object.hasOwn(x,k)&&printable(x[k]))||
    !numberFields.every(k=>Object.hasOwn(x,k)&&reduced(x[k])))
  throw Error('invalid clock receipt encoding');
 return JSON.stringify(x,keys);
}
const exact=x=>fractionText(fromDouble(x));
export function issueExact({repository,commit,run,action,privateKey,clock=new NodeClock(),coordinateDt=1,nonce=randomUUID(),previous='0'.repeat(64)}){
 if(!repository||!commit||!run||!action||!privateKey||!(coordinateDt>0))throw Error('missing binding');
 clock.advance(coordinateDt);
 const state=clock.state();
 const body={schema:'e47-signed-tick-v2',repository,commit,run,action,nonce,previous,
  clock_id:'E47-NodeClock',tau:exact(state.tau),coordinate_t:exact(state.t),phase_time:exact(state.phaseTime),
  lapse:exact(state.lapse),observed_at_utc:new Date().toISOString()};
 const digest=sha(stable2(body));
 return {...body,digest,signature:sign(null,Buffer.from(digest,'hex'),privateKey).toString('base64')};
}
export function checkExact(receipt,{publicKey,repository,commit,run,action,seen=new Set(),maxAgeMs=300000,now=Date.now()}){
 if(!receipt||receipt.schema!=='e47-signed-tick-v2'||receipt.repository!==repository||receipt.commit!==commit||receipt.run!==run||receipt.action!==action)throw Error('scope mismatch');
 const {digest,signature,...body}=receipt;
 const canonical=stable2(body);
 const tau=parseFraction(body.tau),lapse=parseFraction(body.lapse);
 if(tau[0]<0n||lapse[0]<=0n)throw Error('invalid clock');
 const time=Date.parse(body.observed_at_utc);
 if(!Number.isFinite(time)||Math.abs(now-time)>maxAgeMs)throw Error('expired clock receipt');
 if(seen.has(body.nonce))throw Error('replay');
 if(sha(canonical)!==digest||!verify(null,Buffer.from(digest,'hex'),publicKey,Buffer.from(signature,'base64')))throw Error('signature invalid');
 seen.add(body.nonce);return true;
}

