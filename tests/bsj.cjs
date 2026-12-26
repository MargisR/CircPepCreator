const fs=require('fs'),assert=require('assert'),h=fs.readFileSync(require('path').join(__dirname,'..','index.html'),'utf8')
const js=h.split('<script>')[1].split('</script>')[0];new Function(js)
const worker=new Function(js.slice(js.indexOf('async function processFile'),js.indexOf('let selected='))+';return processFile')()
;(async()=>{
let d
for(const x of ['AAA','AGA']){
for(const split of [6,7,9,12]){
const seq='ATGGCT'+x+'GCTGCTGCTTAA'
const file=new Blob(['>dna\n'+seq.slice(split)+seq.slice(0,split)])
for(const on of [false,true]){
await worker(file,5,r=>d=r,new Blob(['>ref\nQQQQQQ']),false,on)
const skip=on&&split!==12
assert.equal(d.num,skip?0:1);assert.equal(d.excludedKR,+skip);assert.equal(d.kept,d.num)
for(const k of [0,1,2,3])assert.equal(d.files[k].size>0,!skip)
}
}
}
await worker(new Blob(['>a\nMAkGG\n>b\nMAarGG\n>c\nMKAAgaAA']),5,r=>d=r,null,true,true)
assert.equal(d.excludedKR,2);assert.equal(d.retained,1)
console.log('Passed single and paired BSJ markers, K/R elsewhere, on/off, direct digestion and paired exports')
})()
