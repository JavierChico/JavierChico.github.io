(() => {
  'use strict';
  const presets={wavelets:[.010,.047],holes:[.030,.055],dividing_chaos:[.022,.059],labyrinth:[.030,.057],coral:[.050,.063],worms:[.046,.065]};
  const model=new GrayScott(256), canvas=document.getElementById('pattern-canvas'),ctx=canvas.getContext('2d'),image=ctx.createImageData(256,256);
  const feed=document.getElementById('feed'),kill=document.getElementById('kill'),speed=document.getElementById('speed'),play=document.getElementById('play'),status=document.getElementById('status'),count=document.getElementById('step-count');
  let running=false,frame=0;
  function draw(){const v=model.v,p=image.data;let finite=true;for(let i=0;i<v.length;i++){if(!Number.isFinite(v[i]))finite=false;const z=Math.max(0,Math.min(1,v[i]/.6)), k=Math.pow(z,.7), j=4*i;p[j]=Math.round(255*k);p[j+1]=Math.round(80*k*k);p[j+2]=Math.round(155*k);p[j+3]=255;}ctx.putImageData(image,0,0);count.textContent=model.steps.toLocaleString();return finite;}
  function state(value){running=value;play.textContent=running?'Pause':'Start';status.textContent=running?'Simulation running.':'Simulation paused.';if(running)frame=requestAnimationFrame(tick);else cancelAnimationFrame(frame);}
  function tick(){if(!running)return;model.advance(Number(speed.value),Number(feed.value),Number(kill.value));const finite=draw();if(!finite){state(false);status.textContent='The simulation became unstable. Reset to try again.';return;}frame=requestAnimationFrame(tick);}
  function labels(){document.getElementById('feed-value').value=Number(feed.value).toFixed(3);document.getElementById('kill-value').value=Number(kill.value).toFixed(3);document.getElementById('speed-value').value=speed.value;}
  function reset(){model.reset();draw();status.textContent=running?'Simulation running.':'Ready to start.';}
  for(const slider of [feed,kill,speed]) slider.addEventListener('input',()=>{labels();if(slider!==speed)document.querySelectorAll('[data-preset]').forEach(b=>b.setAttribute('aria-pressed','false'));});
  document.querySelectorAll('[data-preset]').forEach(button=>{button.setAttribute('aria-pressed',button.dataset.preset==='labyrinth'?'true':'false');button.addEventListener('click',()=>{const [f,k]=presets[button.dataset.preset];feed.value=f;kill.value=k;labels();document.querySelectorAll('[data-preset]').forEach(b=>b.setAttribute('aria-pressed',String(b===button)));reset();});});
  play.addEventListener('click',()=>state(!running));document.getElementById('reset').addEventListener('click',reset);
  document.addEventListener('visibilitychange',()=>{if(document.hidden&&running)state(false);});labels();draw();
})();
