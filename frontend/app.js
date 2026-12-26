const $=id=>document.getElementById(id)
for(const id of 'seq demo file count min run save statusText out help saveOrf'.split(' '))window[id]=$(id)
async function processFile(file,m,send,ref,direct=false,excludeKR=false){
let excludedKR=0
const fragments=new Map()
let retained=0
function digest(header,p){
 const marker=p.match(/[a-z]+/g)
 if(!/^[A-Za-z]+$/.test(p)||marker?.length!==1||marker[0].length>2)throw Error('Missing or invalid BSJ marker at peptide record '+total+'. Use the original mixed-case unmatched FASTA.')
 if(direct&&excludeKR&&/[kr]/.test(marker[0])){excludedKR++;return}
 const first=p.indexOf(marker[0]),left=first+marker[0].length-1,right=first+1
 const u=p.toUpperCase()
 let lo=0,hi=p.length
 for(let j=0;j<u.length;j++){
 if(u[j]==='K'||u[j]==='R'){
 if(j+1<=left)lo=j+1
 else{hi=j+1;break}
 }
 }
 if(left-lo<2||hi-right<2)return
 const size=hi-lo
 retained++
 fragments.set(size,(fragments.get(size)||0)+1)
 buf[6]+=header+'|tryptic_range='+(lo+1)+'-'+hi+'|tryptic_aa='+size+'\n'+p.slice(lo,hi)+'\n'
 if(buf[6].length>=1048576)flush()
}

const index=new Map(),unmatched=new Map()
let proteins=0,kept=0,keptHits=0
const weight=ref?ref.size/(file.size+ref.size):0
if(ref){
 let protein='',started=false,tail='',decoderRef=new TextDecoder()
 function finish(){
 if(!started)return
 if(!protein||!/[A-Z]/.test(protein))throw Error('Empty reference sequence at record '+(proteins+1))
 proteins++
 for(let i=protein.indexOf('M');i>=0&&i+5<=protein.length;i=protein.indexOf('M',i+1)){
 const key=protein.slice(i,i+5)
 let list=index.get(key)
 if(!list)index.set(key,list=[])
 if(list[list.length-1]!==protein)list.push(protein)
 }
 protein=''
 }
 function readLine(line){
 line=line.trim()
 if(!line)return
 if(line.startsWith('>')){
 finish()
 if(!line.slice(1).trim())throw Error('Missing reference FASTA identifier.')
 started=true;return
 }
 const residues=line.replace(/\s/g,'').toUpperCase()
 if(!started||!/^[A-Z*]+$/.test(residues))throw Error('Check reference protein FASTA near record '+(proteins+1)+'. Use letters or * only.')
 protein+=residues
 }
 for(let pos=0;pos<ref.size;pos+=262144){
 const chunk=await ref.slice(pos,pos+262144).arrayBuffer()
 const lines=(tail+decoderRef.decode(chunk,{stream:pos+chunk.byteLength<ref.size})).split(/[\r\n]/)
 tail=lines.pop()
 for(const line of lines)readLine(line)
 send({phase:'reference',proteins,ratio:(pos+chunk.byteLength)/(file.size+ref.size)})
 }
 readLine(tail);finish()
 if(!proteins)throw Error('The reference FASTA is empty.')
}

const bins=new Map(),parts=Array.from({length:7},()=>[]),bad=[]
let total=0,hits=0,invalid=0,num=0,batches=0,preview='',buf=Array(7).fill(''),bytes=0,last=0
function flush(){
 if(!buf[0]&&!buf[6])return
 for(let k=0;k<7;k++)if(buf[k])parts[k].push(new Blob([buf[k]]))
 buf=Array(7).fill('')
}
function update(force=false){
 const now=performance.now()
 if(force||now-last>=160){send({total,num,batches,ratio:Math.min(.999,weight+(1-weight)*bytes/file.size)});last=now}
}
function record(name,s){
 if(direct){
 if(!name)throw Error('Every peptide needs a FASTA header.')
 total++;digest('>'+name,s);num=retained
 if(total%5000===0){flush();batches++;update(true)}
 else if(total%100===0)update()
 return
 }
 total++
 if(!name||!/^[ACGT]+$/.test(s)){
 invalid++;if(bad.length<10)bad.push(total)
 }else{
 const n=s.length,before=num,prevKept=kept
 let d=s+s,stop=[Infinity,Infinity,Infinity],aa=new Uint8Array(d.length)
for(let i=d.length-3;i>=0;i--){
let k=0
for(let j=i;j<i+3;j++)k=k*4+'TCAG'.indexOf(d[j])
aa[i]='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'.charCodeAt(k)
}
for(let i=d.length-3;i>=0;i--){
if(aa[i]===42)stop[i%3]=i
let e=stop[i%3]
if(aa[i]!==77||n-i<6||e-n<6||e+3-i>n||e-i<3*m)continue
let p=''
for(let j=i;j<e;j+=3)p+=String.fromCharCode(aa[j]+(j<=n&&j+3>=n?32:0))
if(excludeKR&&/[kr]/.test(p)){excludedKR++;continue}
const header='>'+name+'|record='+total+'|start='+(i+1)+'|aa='+p.length

 num++;bins.set(p.length,(bins.get(p.length)||0)+1)
 const pep=header+'\n'+p+'\n'
 if(num<=20)preview+=pep.slice(0,2000)+(pep.length>2000?'…\n':'')
 buf[0]+=pep
 buf[1]+=header+'\n'+d.slice(i,e+3)+'\n'
 if(ref){
 const query=p.toUpperCase()
 const found=index.get(query.slice(0,5))?.some(protein=>protein.includes(query))
 const slot=found?4:2
 buf[slot]+=pep
 buf[slot+1]+=header+'\n'+d.slice(i,e+3)+'\n'
 if(!found){digest(header,p);kept++;unmatched.set(p.length,(unmatched.get(p.length)||0)+1)}
 }
 if(buf[1].length>=1048576)flush()
 }
 if(num>before)hits++;if(kept>prevKept)keptHits++
 }
 if(total%5000===0){flush();batches++;update(true)}
 else if(total%100===0)update()
}
let name=null,seq='',carry=''
function line(raw){
 const t=raw.trim()
 if(!t)return
 if(t.startsWith('>')){
 if(name!==null)record(name,seq)
 name=t.slice(1).trim().split(/\s/)[0];seq=''
 }else{
 if(direct){
 if(name===null)throw Error('Select a peptide FASTA with headers.')
 seq+=t.replace(/\s/g,'');return
 }
 if(name===null)name='circRNA_01'
 seq+=t.replace(/\s/g,'').toUpperCase().replaceAll('U','T')
 }
}
const decoder=new TextDecoder()
for(let offset=0;offset<file.size;offset+=262144){
 const chunk=await file.slice(offset,offset+262144).arrayBuffer()
 const str=carry+decoder.decode(chunk,{stream:offset+chunk.byteLength<file.size})
 const lines=str.split(/[\r\n]/)
 carry=lines.pop()
 for(let j=0;j<lines.length;j++){
 if(j%100===0)bytes=offset+chunk.byteLength*j/lines.length
 line(lines[j])
 }
 bytes=offset+chunk.byteLength;update()
}
line(carry)
if(name!==null)record(name,seq)
if(!total)throw Error('No sequences found. Check the input file.')
if(total%5000)batches++
flush()
send({done:true,excludedKR,excludeKR,fragments,retained,direct,proteins,kept,keptHits,unmatched,total,hits,invalid,bad,num,batches,preview,bins,files:parts.map(list=>new Blob(list,{type:'text/plain'}))})
}
let selected=null,worker=null,files=[],workerURL
function lock(busy){
 for(const id of ['excludeKR','digestRun','digestInput','refFile','removeRef','min','run','pick','file','clearBtn','seq','demo'])$(id).disabled=busy
 $('tracking').hidden=!busy
}
function reset(){
 $('secondResult').hidden=true;$('digestResult').hidden=true;$('filtered').hidden=true;files=[];save.hidden=saveOrf.hidden=$('summary').hidden=true
 statusText.textContent='Ready to analyze batches of up to 5,000 sequences.'
 out.textContent=''
}
seq.oninput=()=>{selected=null;seq.placeholder='Paste a DNA or RNA sequence here';count.textContent=seq.value.length.toLocaleString()+' characters';reset()}
min.oninput=reset
$('excludeKR').onchange=reset
$('refFile').onchange=reset
$('removeRef').onclick=()=>{$('refFile').value='';reset()}
demo.onclick=()=>{seq.value='>circRNA_01\nGCUUACGGUUAACCCCAUGGAACCU\n>circRNA_02\nTTTAAAGGATAACCCCATGGCTTACGGTGGT\n>circRNA_03\nGCUUACGGUUAACCCCAUGGAACCU\n>circRNA_04\nCCCCCCCCCCCCCCCCCCCCCCCC';seq.oninput()}

file.onchange=()=>{
 if(!file.files.length)return
 selected=file.files[0];file.value='';seq.value=''
 seq.placeholder='File selected for streaming. Paste text here to replace the file.'
 count.textContent=selected.name+' · '+selected.size.toLocaleString()+' bytes'
 reset()
}
function stop(message){
 if(worker)worker.terminate()
 worker=null
 if(workerURL)URL.revokeObjectURL(workerURL)
 lock(false);statusText.textContent=message
}
$('cancel').onclick=()=>stop('Analysis canceled. Partial outputs discarded.')
run.onclick=()=>startRun(false)
$('digestInput').onchange=reset
$('digestRun').onclick=()=>startRun(true)
async function screen(file,ref,send){
 const queries=new Map(),matched=new Set(),bins=new Map()
 const weight=2*file.size+ref.size
 async function read(f,offset,line,end){
 const decoder=new TextDecoder()
 let tail=''
 for(let i=0;i<f.size;i+=262144){
 const chunk=await f.slice(i,i+262144).arrayBuffer()
 const rows=(tail+decoder.decode(chunk,{stream:i+chunk.byteLength<f.size})).split(/[\n\r]/)
 tail=rows.pop()
 for(const row of rows)if(row.trim())line(row.trim())
 send({ratio:(offset+i+chunk.byteLength)/weight})
 }
 if(tail.trim())line(tail.trim())
 end()
 }
 const key=(s,i)=>(((s.charCodeAt(i)*32+s.charCodeAt(i+1))*32+s.charCodeAt(i+2))*32+s.charCodeAt(i+3))
 await read(file,0,t=>{
 if(t.startsWith('>'))return
 const q=t.toUpperCase(),k=key(q,0)
 if(!queries.has(k))queries.set(k,new Set())
 queries.get(k).add(q)
 },()=>{})
 let protein='',records=0
 function finish(){
 if(!records)return
 if(!/[A-Z]/.test(protein))throw Error('Empty reference protein at record '+records)
 for(let i=0;i<=protein.length-4;i++){
 const k=key(protein,i),list=queries.get(k)
 if(!list)continue
 for(const q of list)if(protein.startsWith(q,i)){matched.add(q);list.delete(q)}
 if(!list.size)queries.delete(k)
 }
 protein=''
 }
 await read(ref,file.size,t=>{
 if(t.startsWith('>')){
 if(!t.slice(1).trim())throw Error('Missing protein identifier.')
 finish();records++;return
 }
 const s=t.replace(/\s/g,'').toUpperCase()
 if(!records||!/^[A-Z*]+$/.test(s))throw Error('Invalid reference FASTA at protein '+records)
 protein+=s
 },finish)
 if(!records)throw Error('Empty reference proteome.')
 queries.clear()
 let head='',total=0,kept=0
 const parts=[[],[],[]],buf=['','','']
 function flush(k){if(buf[k])parts[k].push(new Blob([buf[k]]));buf[k]=''}
 await read(file,file.size+ref.size,t=>{
 if(t.startsWith('>')){head=t;return}
 total++
 const k=matched.has(t.toUpperCase())?1:0
 if(!k){kept++;bins.set(t.length,(bins.get(t.length)||0)+1)}
 buf[k]+=head+'\n'+t+'\n'
 buf[2]+=head+'|second_screen='+(k?'removed':'retained')+'\n'+t+'\n'
 if(buf[2].length>=1048576)flush(2)
 if(buf[k].length>=1048576)flush(k)
 },()=>{flush(0);flush(1);flush(2)})
 send({done:true,total,kept,bins,records,outputs:parts.map(p=>new Blob(p,{type:'text/plain'}))})
}
function second(d){
 const ref=$('refFile').files[0]
 if(!ref)return
 const prev=statusText.textContent
 const start=performance.now()
 lock(true)
 $('meter').value=0;$('eta').textContent='Starting second screen…'
 statusText.textContent='Screening BSJ-spanning tryptic peptides against the reference proteome…'
 function fail(msg){stop('Second screen failed. '+msg+' Earlier results remain available.')}
 try{
 workerURL=URL.createObjectURL(new Blob([screen.toString(),'\nonmessage=e=>screen(e.data.file,e.data.ref,x=>postMessage(x)).catch(err=>postMessage({error:err.message}))'],{type:'text/javascript'}))
 const active=worker=new Worker(workerURL)
 active.onerror=e=>{if(worker===active)fail(e.message)}
 active.onmessage=({data:r})=>{
 if(worker!==active)return
 if(r.error)return fail(r.error)
 if(!r.done){
 $('meter').value=r.ratio
 const seconds=Math.ceil((performance.now()-start)/1000*(1-r.ratio)/r.ratio)
 $('eta').textContent='Second screen · '+Math.floor(100*r.ratio)+'% · '+(r.ratio?'About '+seconds+' s remaining':'Estimating…')
 return
 }
 if(r.total!==d.retained)return fail('Fragment count mismatch.')
 stop(prev+' Second screen complete.')
 $('secondResult').hidden=false
 $('secondCount').textContent=ref.name+' · '+r.records.toLocaleString('en-US')+' proteins · '+(r.total-r.kept).toLocaleString('en-US')+' matches removed · '+r.kept.toLocaleString('en-US')+' retained.'+(r.kept?'':' No retained fragments to plot.')
 r.outputs.forEach((f,i)=>{
 files[7+i]=f
 const btn=$(['secondSave','secondMatched','allScreened'][i])
 btn.disabled=!f.size;btn.onclick=()=>download(7+i)
 })
 report(r.bins,r.total,r.kept,'S',r.total-r.kept)
 }
 active.postMessage({file:files[6],ref})
 }catch(e){fail(e.message)}
}
function startRun(direct){
 reset()
 const m=direct?5:Number(min.value)
 if(!Number.isInteger(m)||m<5)return stop('Enter a whole number of 5 or greater.')
 const source=direct?$('digestInput').files[0]:selected
 if(direct&&!source)return stop('Select an unmatched peptide FASTA first.')
 const actual=source||new Blob([seq.value])
 if(!actual.size)return stop('Import a FASTA file or paste sequences first.')
 lock(true);$('meter').value=0;$('eta').textContent='Estimating time remaining…'
 statusText.textContent='Starting analysis…'
 const start=performance.now()
 try{
 workerURL=URL.createObjectURL(new Blob([processFile.toString(), '\nonmessage=e=>processFile(e.data.source,e.data.m,x=>postMessage(x),e.data.ref,e.data.direct,e.data.excludeKR).catch(err=>postMessage({error:err.message}))'],{type:'text/javascript'}))
 const active=worker=new Worker(workerURL)
 worker.onerror=e=>{if(active===worker)stop(e.message||'Unable to run the background worker. Try opening the file in Chrome or Edge.')}
 worker.onmessage=({data:d})=>{
 if(active!==worker)return
 if(d.error)return stop(d.error)
 if(!d.done){
 $('meter').value=d.ratio
 const seconds=Math.ceil((performance.now()-start)/1000*(1-d.ratio)/d.ratio)
 $('eta').textContent=Math.floor(d.ratio*100)+'% · '+(d.ratio>=.999?'Finishing…':d.ratio>0?'About '+Math.floor(seconds/60)+' min '+seconds%60+' s remaining':'Estimating time remaining…')
 if(d.phase==='reference'){statusText.textContent='Indexing reference proteins · '+d.proteins.toLocaleString();return}
 statusText.textContent=d.total.toLocaleString()+' records processed · '+d.batches+' batches completed · '+d.num.toLocaleString()+' peptides'
 return
 }
 files=d.files
 const krInfo=d.excludeKR?' · Peptides excluded for K/R at the BSJ: '+d.excludedKR.toLocaleString('en-US'):''

 if(d.direct||d.proteins){
 const parents=d.direct?d.total-d.excludedKR:d.kept
 $('digestResult').hidden=false
 $('tryCount').textContent=d.retained.toLocaleString('en-US')+' retained fragments from '+parents.toLocaleString('en-US')+' unmatched peptide records.'+(d.retained?'':' No fragments to plot.')
 $('trySave').disabled=!d.retained
 $('trySave').onclick=()=>download(6)
 report(d.fragments,parents,d.retained,'T',0)
 }
 if(d.direct){stop('Digestion complete · '+d.batches+' batch(es)'+krInfo);second(d);return}
 stop('100% complete · '+d.batches+' batch(es) · '+d.num+' peptides from '+d.hits+' of '+d.total+' input records. '+(d.total-d.invalid-d.hits)+' without candidate peptides.'+krInfo+(d.invalid?' Skipped '+d.invalid+' invalid records (first IDs by position: '+d.bad.join(', ')+').':''))
 out.textContent=d.num?'Peptide preview (up to 20 records, 2,000 characters each)\n\n'+d.preview:''
 save.hidden=saveOrf.hidden=!d.num
 const removed=d.proteins?d.num-d.kept:'Not applied'
 report(d.bins,d.total-d.invalid,d.hits,'',removed)
 if(d.proteins){
 $('filtered').hidden=false
 $('refStats').textContent=$('refFile').files[0].name+' · '+d.proteins+' proteins · '+(d.num-d.kept)+' matched peptides · '+d.kept+' unmatched peptides'
 ;['uPep','uOrf','mPep','mOrf'].forEach((id,i)=>{$(id).disabled=!files[i+2].size;$(id).onclick=()=>download(i+2)})
 $('noU').hidden=!!d.kept
 report(d.unmatched,d.total-d.invalid,d.keptHits,'U',removed)
 second(d)
 }
 }
 worker.postMessage({source:actual,m,direct,excludeKR:$('excludeKR').checked,ref:direct?null:$('refFile').files[0]})
 }catch(e){stop(e.message)}
}
function download(k){
 const a=document.createElement('a');a.href=URL.createObjectURL(files[k])
 a.download=k===9?'Trypticdigestion_screened.fasta':k===7?'Trypticdigestion_unmatched.fasta':k===8?'Trypticdigestion_matched.fasta':k===6?'Trypticdigestion.fasta':'CircPepCreator_'+['peptides','ORFs','unmatched_peptides','unmatched_ORFs','matched_peptides','matched_ORFs'][k]+'.fasta';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000)
}
save.onclick=()=>download(0)
saveOrf.onclick=()=>download(1)
reset()
function makeXls(rows,bins){
 // Excel BIFF2 worksheet with numeric cells and ASCII labels.
 const chunks=[]
 const word=x=>[x&255,x>>>8&255]
 function rec(type,data){chunks.push(Uint8Array.from([...word(type),...word(data.length),...data]))}
 rec(9,[2,0,16,0])
 for(const [col,width] of [40,18,16,4,22,18].entries())rec(36,[col,col,0,width])
 function cell(r,c,v){
 if(v==null)return
 const addr=[...word(r),...word(c),0,0,0]
 if(typeof v==='number'){
 const d=new DataView(new ArrayBuffer(8));d.setFloat64(0,v,true)
 rec(3,[...addr,...new Uint8Array(d.buffer)])
 }else{
 const t=new TextEncoder().encode(v)
 rec(4,[...addr,t.length,...t])
 }
 }
 ;['Metric','Value','Unit'].forEach((v,i)=>cell(0,i,v))
 rows.forEach(([label,value],i)=>{
 cell(i+1,0,label);cell(i+1,1,value==null?null:Number(value));cell(i+1,2,i===3?'percent':i<2?'sequences':i===2?'peptides':'aa')
 })
 cell(0,4,'Peptide length (aa)');cell(0,5,'Retained count')
 let row=1,col=4
 for(const [length,count] of [...bins].sort((a,b)=>a[0]-b[0])){
 if(row>=16384){row=1;col+=2;cell(0,col,'Peptide length (aa)');cell(0,col+1,'Retained count')}
 cell(row,col,length);cell(row++,col+1,count)
 }
 rec(10,[])
 return new Blob(chunks,{type:'application/vnd.ms-excel'})
}
function report(bins,count,hits,suffix,removed){
 const el=id=>$(id+suffix)
 const prefix=suffix==='S'?'Trypticdigestion_unmatched_':suffix==='T'?'Trypticdigestion_':suffix?'CircPepCreator_unmatched_':'CircPepCreator_'
 const sizes=Array.from(bins.keys()).sort((a,b)=>a-b)
 let n=0,sum=0,peak=0
 for(const [s,f] of bins){n+=f;sum+=s*f;peak=Math.max(peak,f)}
 const mean=n?sum/n:0
 const sd=n?Math.sqrt(sizes.reduce((a,s)=>a+bins.get(s)*(s-mean)**2,0)/n):0
 function at(i){for(const s of sizes){i-=bins.get(s);if(i<0)return s}}
 const median=n?(at(Math.floor((n-1)/2))+at(Math.floor(n/2)))/2:null
 const rows=[['FASTA sequences analyzed',count],[suffix?'FASTA sequences with no peptides remaining':'FASTA sequences without peptides',count-hits],[suffix?'Unmatched peptides':'Peptides created',n],['Peptides removed by proteome filter',removed],['Minimum length',sizes[0]],['Maximum length',sizes[sizes.length-1]],['Mean length',n?mean.toFixed(2):null],['Standard deviation',n?sd.toFixed(2):null],['Median length',median]]
 if(suffix==='T')rows.splice(0,4,['Unmatched peptides digested',count],['Parents without a qualifying fragment',count-n],['Retained tryptic peptides',n],['Retention (%)',count?(100*n/count).toFixed(2):null])
 if(suffix==='S')rows.splice(0,4,['Tryptic peptides screened',count],['Removed by second screen',removed],['Retained tryptic peptides',n],['Retention (%)',count?(100*n/count).toFixed(2):null])
 const csvText=['Metric,Value,Unit',...rows.map(([k,v],i)=>[k,v??'',(suffix==='T'||suffix==='S')&&i===3?'percent':i<2?'sequences':i<=3?'peptides':'aa'].join(','))].join('\r\n')+'\r\n'
 if(suffix==='S')el('xls').onclick=()=>{
 const link=document.createElement('a')
 link.href=URL.createObjectURL(makeXls(rows,bins))
 link.download=prefix+'statistics.xls'
 link.click()
 setTimeout(()=>URL.revokeObjectURL(link.href),60000)
 }
 el('csv').onclick=()=>{
 const link=document.createElement('a')
 link.href=URL.createObjectURL(new Blob([csvText],{type:'text/csv;charset=utf-8'}))
 link.download=prefix+'statistics.csv'
 link.click()
 setTimeout(()=>URL.revokeObjectURL(link.href),60000)
 }
 el('metrics').innerHTML=rows.map(([k,v])=>'<tr><th scope="row">'+k+'</th><td>'+(v??'—')+'</td></tr>').join('')
 el('summary').hidden=false
 el('plot').hidden=!n
 if(!n)return
 const c=el('chart'),g=c.getContext('2d')
 g.setTransform(3,0,0,3,0,0)
 g.fillStyle='#fff';g.fillRect(0,0,800,480)
 function label(t,x,y,size=17,align='center',bold=false){
 g.fillStyle='#123d32';g.font=(bold?'bold ':'')+size+'px Arial';g.textAlign=align;g.fillText(t,x,y)}
 label(suffix==='S'?'Tryptic peptides absent from the reference':suffix==='T'?'BSJ-spanning tryptic peptide lengths':suffix?'Unmatched peptide length distribution':'Peptide length distribution',400,39,24,'center',true)
 const left=104,w=664,bottom=400,height=325
 const step=Math.ceil(peak/5),top=Math.ceil(peak/step)*step
 for(let i=0;i<=top;i+=step){
 let y=bottom-height*i/top
 g.fillStyle='#d5e5df';g.fillRect(left,y,w,1);label(i,left-10,y+6,16,'right')}
 const lo=sizes[0],hi=sizes[sizes.length-1],span=hi-lo+1,unit=w/span
 const x=s=>left+(s-lo+.5)*unit
 let width=Math.min(80,Math.max(.5,unit*.76))
 for(const [s,f] of bins){
 let h=height*f/top
 g.fillStyle='#08785b';g.fillRect(x(s)-width/2,bottom-h,width,h)
 if(span<=12)label(f,x(s),bottom-h-8,16,'center',true)}
 const tick=Math.max(1,Math.ceil(span/8))
 for(let i=lo;i<=hi;i+=tick)label(i,x(i),425,16)
 label('Peptide length (aa)',436,462,19,'center',true)
 g.save();g.translate(28,238);g.rotate(-Math.PI/2);label('Abundance (peptide count)',0,0,18,'center',true);g.restore()
el('png').onclick=()=>{const a=document.createElement('a');a.download=prefix+'length_distribution.png';a.href=el('chart').toDataURL('image/png');a.click()}
}
