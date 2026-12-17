const $ = s => document.querySelector(s);
renderMathInElement($('article'), {delimiters:[{left:'$$',right:'$$',display:true},{left:'$',right:'$',display:false}],throwOnError:true});
const slider=$('figure input');
document.querySelectorAll('article pre code.language-python').forEach((code, i) => {
  const pre = code.parentElement;
  const plot = pre.previousSibling?.previousSibling?.nodeValue?.startsWith('plot:') ||
    pre.previousSibling?.nodeValue?.startsWith('plot:');
  const button = document.createElement('button');
  button.className = 'download';
  button.textContent = plot ? '下载绘图脚本 .py' : '下载算例 .py';
  button.onclick = () => {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([code.textContent], {type:'text/plain;charset=utf-8'}));
    link.download = location.pathname.split('/').pop().replace(/\.html$/, '') + '-' + (i+1) + '.py';
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 30000);
  };
  pre.before(button);
  if (plot) {
    const details = document.createElement('details');
    const summary = document.createElement('summary');
    summary.textContent = '展开绘图代码（NumPy、Matplotlib）';
    pre.before(details);
    details.append(summary, pre);
  }
});
if(slider){
  function update(){
    const p=Number(slider.value), r=28.5*p;
    $('ellipse').setAttribute('rx',r);
    $('#dim').setAttribute('d','M'+(174-r)+' 117v10m0 -5h'+(2*r)+'m0 -5v10');
    $('#width').textContent=(1.25*p).toFixed(3)+' mm';
    $('output').textContent=p.toFixed(1)+' MPa';
  }
  slider.oninput=update;update();
}
if($('#search')){
  function filter(){
    const term=$('#search').value.trim().toLowerCase();
    let n=0;
    document.querySelectorAll('h2').forEach(h=>{
      const list=h.nextElementSibling;
      let found=0;
      [...list.children].forEach((li,i)=>{
        li.value=list.start+i;
        li.hidden=!(h.textContent+li.textContent).toLowerCase().includes(term);
        if(!li.hidden)found++;
      });
      n+=found;h.hidden=list.hidden=!found;
    });
    $('#count').textContent=n+' 章';
  }
  $('#search').oninput=filter;filter();
}
