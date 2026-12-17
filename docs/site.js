const $ = s => document.querySelector(s);
renderMathInElement($('article'), {delimiters:[{left:'$$',right:'$$',display:true},{left:'$',right:'$',display:false}],throwOnError:true});
const slider=$('figure input');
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
