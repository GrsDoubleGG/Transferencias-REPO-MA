const O = require("./modelo.js");
const casos = [["jupiter",10,1,"2026-11-08"],["saturno",2,1,"2026-11-08"],["marte",3,-1,"2026-11-08"],["neptuno",1.5,1,"2026-11-08"]];
const tRef = (f)=> (Date.parse(f+"T00:00:00Z") - Date.parse("2000-01-01T12:00:00Z"))/1000;
const out={};
for (const [d,rp,lado,f] of casos){
  const s=O.sistemaSolar("ideal"); const t=Date.now();
  const dz=O.disenarHohmannSobrevuelo(s,"tierra",d,rp*O.PLANETAS[d].radio,tRef(f),lado);
  const res=O.simular(s,dz.t0,dz.r0,dz.v0,dz.t0+dz.h.t_vuelo+8*O.ANIO,{excluir:["tierra"]});
  const ent=res.de("entrada",d)[0], sal=res.de("salida",d)[0];
  out[d]={t0:dz.t0, rp:dz.rp, vinf:ent.datos.v_inf, de:sal.datos.de_sol, dsoi:sal.datos.delta_soi, n:res.t.length, ms:Date.now()-t};
}
console.log(JSON.stringify(out));
