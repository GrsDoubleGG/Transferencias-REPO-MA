/* Orbitas: port a JavaScript del paquete Python (dos_cuerpos.py, cuerpos.py, conicas.py).
   Unidades km, s, rad. Tiempo en segundos desde J2000. */
(function (raiz) {
  "use strict";
  const UA = 149597870.7, DIA = 86400, ANIO = 365.25 * DIA, MU_SOL = 1.32712440018e11;
  const PLANETAS = {
    mercurio: { id: "199", mu: 2.2032e4, radio: 2439.7, a: 0.38709927, e: 0.20563593, i: 7.00497902, Omega: 48.33076593, varpi: 77.45779628, L: 252.25032350 },
    venus:    { id: "299", mu: 3.24859e5, radio: 6051.8, a: 0.72333566, e: 0.00677672, i: 3.39467605, Omega: 76.67984255, varpi: 131.60246718, L: 181.97909950 },
    tierra:   { id: "399", mu: 3.986004418e5, radio: 6378.137, a: 1.00000261, e: 0.01671123, i: -0.00001531, Omega: 0.0, varpi: 102.93768193, L: 100.46457166 },
    marte:    { id: "499", mu: 4.282837e4, radio: 3396.19, a: 1.52371034, e: 0.09339410, i: 1.84969142, Omega: 49.55953891, varpi: -23.94362959, L: -4.55343205 },
    jupiter:  { id: "599", mu: 1.26686534e8, radio: 71492.0, a: 5.20288700, e: 0.04838624, i: 1.30439695, Omega: 100.47390909, varpi: 14.72847983, L: 34.39644051 },
    saturno:  { id: "699", mu: 3.7931187e7, radio: 60268.0, a: 9.53667594, e: 0.05386179, i: 2.48599187, Omega: 113.66242448, varpi: 92.59887831, L: 49.95424423 },
    urano:    { id: "799", mu: 5.793939e6, radio: 25559.0, a: 19.18916464, e: 0.04725744, i: 0.77263783, Omega: 74.01692503, varpi: 170.95427630, L: 313.23810451 },
    neptuno:  { id: "899", mu: 6.836529e6, radio: 24764.0, a: 30.06992276, e: 0.00859048, i: 1.77004347, Omega: 131.78422574, varpi: 44.96476227, L: -55.12002969 },
  };
  const ORDEN = ["mercurio", "venus", "tierra", "marte", "jupiter", "saturno", "urano", "neptuno"];
  const rad = (g) => g * Math.PI / 180;

  // ---------------- vectores
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const mul = (a, k) => [a[0] * k, a[1] * k, a[2] * k];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = (a) => Math.hypot(a[0], a[1], a[2]);
  const anguloEntre = (a, b) => Math.acos(Math.max(-1, Math.min(1, dot(a, b) / (norm(a) * norm(b)))));

  // ---------------- dos cuerpos
  const energia = (r, v, mu) => 0.5 * dot(v, v) - mu / norm(r);
  const periodo = (a, mu) => 2 * Math.PI * Math.sqrt(a * a * a / mu);
  const envolver = (M) => { const x = (M + Math.PI) % (2 * Math.PI); return (x < 0 ? x + 2 * Math.PI : x) - Math.PI; };

  function keplerEliptica(M, e) {
    M = envolver(M);
    let E = e < 0.8 ? M : Math.PI * Math.sign(M);
    for (let k = 0; k < 60; k++) {
      const dE = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
      E -= dE;
      if (Math.abs(dE) < 1e-14 * (1 + Math.abs(E))) break;
    }
    return E;
  }
  function keplerHiperbolica(M, e) {
    let F = Math.abs(M) < 1 ? Math.cbrt(6 * M / (1 + 5 * (e - 1))) : Math.asinh(M / e);
    for (let k = 0; k < 200; k++) {
      const dF = (e * Math.sinh(F) - F - M) / (e * Math.cosh(F) - 1);
      F -= dF;
      if (Math.abs(dF) < 1e-14 * (1 + Math.abs(F))) break;
    }
    return F;
  }
  function anomaliaMedia(nu, e) {
    if (e < 1) {
      const E = 2 * Math.atan2(Math.sqrt(1 - e) * Math.sin(nu / 2), Math.sqrt(1 + e) * Math.cos(nu / 2));
      return E - e * Math.sin(E);
    }
    const F = 2 * Math.atanh(Math.sqrt((e - 1) / (e + 1)) * Math.tan(nu / 2));
    return e * Math.sinh(F) - F;
  }
  function anomaliaVerdadera(M, e) {
    if (e < 1) {
      const E = keplerEliptica(M, e);
      return 2 * Math.atan2(Math.sqrt(1 + e) * Math.sin(E / 2), Math.sqrt(1 - e) * Math.cos(E / 2));
    }
    const F = keplerHiperbolica(M, e);
    return 2 * Math.atan(Math.sqrt((e + 1) / (e - 1)) * Math.tanh(F / 2));
  }
  function rotacion(Om, i, w) {
    const cO = Math.cos(Om), sO = Math.sin(Om), ci = Math.cos(i), si = Math.sin(i), cw = Math.cos(w), sw = Math.sin(w);
    return [[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
            [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
            [sw * si, cw * si, ci]];
  }
  const aplicar = (Q, x) => [Q[0][0] * x[0] + Q[0][1] * x[1] + Q[0][2] * x[2],
                             Q[1][0] * x[0] + Q[1][1] * x[1] + Q[1][2] * x[2],
                             Q[2][0] * x[0] + Q[2][1] * x[1] + Q[2][2] * x[2]];

  function elementosAEstado(a, e, i, Om, w, nu, mu, Q) {
    const p = a * (1 - e * e);
    const cn = Math.cos(nu), sn = Math.sin(nu), rr = p / (1 + e * cn), k = Math.sqrt(mu / p);
    Q = Q || rotacion(Om, i, w);
    return [aplicar(Q, [rr * cn, rr * sn, 0]), aplicar(Q, [-k * sn, k * (e + cn), 0])];
  }
  function estadoAElementos(r, v, mu) {
    const rn = norm(r), h = cross(r, v), hn = norm(h), hu = mul(h, 1 / hn);
    const eps = 0.5 * dot(v, v) - mu / rn;
    const ev = sub(mul(cross(v, h), 1 / mu), mul(r, 1 / rn));
    let e = norm(ev);
    const i = Math.acos(Math.max(-1, Math.min(1, hu[2])));
    const N = [-h[1], h[0], 0], Nn = norm(N);
    let Nu, Om;
    if (Nn > 1e-11 * hn) { Nu = mul(N, 1 / Nn); Om = (Math.atan2(Nu[1], Nu[0]) + 2 * Math.PI) % (2 * Math.PI); }
    else { Nu = [1, 0, 0]; Om = 0; }
    const ang = (d, hacia) => Math.atan2(dot(cross(d, hacia), hu), dot(d, hacia));
    const ru = mul(r, 1 / rn);
    let w, nu;
    if (e > 1e-11) { const eu = mul(ev, 1 / e); w = (ang(Nu, eu) + 2 * Math.PI) % (2 * Math.PI); nu = ang(eu, ru); }
    else { e = 0; w = 0; nu = ang(Nu, ru); }
    const a = Math.abs(e - 1) > 1e-12 ? -mu / (2 * eps) : Infinity;
    return { a, e, i, Omega: Om, omega: w, nu, h: hn, energia: eps, p: hn * hn / mu };
  }
  function propagarKepler(r0, v0, mu, dt, el) {
    el = el || estadoAElementos(r0, v0, mu);
    const n = Math.sqrt(mu / Math.pow(Math.abs(el.a), 3));
    const M = anomaliaMedia(el.nu, el.e) + n * dt;
    const nu = anomaliaVerdadera(M, el.e);
    return elementosAEstado(el.a, el.e, el.i, el.Omega, el.omega, nu, mu);
  }
  function tiempoDesdePeriapsis(r, v, mu) {
    const el = estadoAElementos(r, v, mu);
    return anomaliaMedia(el.nu, el.e) / Math.sqrt(mu / Math.pow(Math.abs(el.a), 3));
  }

  // ---------------- cuerpos
  function hermite(t, r, v) {        // t (n), r/v arreglos de [x,y,z]
    return function (tt) {
      let lo = 0, hi = t.length - 1;
      if (tt <= t[0]) tt = t[0];
      if (tt >= t[hi]) tt = t[hi];
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (t[m] <= tt) lo = m; else hi = m; }
      const h = t[hi] - t[lo], s = (tt - t[lo]) / h, s2 = s * s, s3 = s2 * s;
      const R = [0, 0, 0], V = [0, 0, 0];
      for (let c = 0; c < 3; c++) {
        const p0 = r[lo][c], p1 = r[hi][c], m0 = v[lo][c] * h, m1 = v[hi][c] * h;
        R[c] = (2 * s3 - 3 * s2 + 1) * p0 + (s3 - 2 * s2 + s) * m0 + (-2 * s3 + 3 * s2) * p1 + (s3 - s2) * m1;
        V[c] = ((6 * s2 - 6 * s) * p0 + (3 * s2 - 4 * s + 1) * m0 + (-6 * s2 + 6 * s) * p1 + (3 * s2 - 2 * s) * m1) / h;
      }
      return [R, V];
    };
  }
  function planeta(nombre, modo, tabla) {
    const p = PLANETAS[nombre], a = p.a * UA, n = Math.sqrt(MU_SOL / (a * a * a));
    let estado;
    if (modo === "ideal") {
      const L0 = rad(p.L), Q = rotacion(0, 0, 0);
      estado = (t) => elementosAEstado(a, 0, 0, 0, 0, L0 + n * t, MU_SOL, Q);
    } else if (modo === "horizons" && tabla) {
      estado = hermite(tabla.t, tabla.r, tabla.v);
    } else {
      const Om = rad(p.Omega), w = rad(p.varpi - p.Omega), M0 = rad(p.L - p.varpi), i = rad(p.i), Q = rotacion(Om, i, w);
      estado = (t) => elementosAEstado(a, p.e, i, Om, w, anomaliaVerdadera(M0 + n * t, p.e), MU_SOL, Q);
    }
    return { nombre, mu: p.mu, radio: p.radio, a, n, rSoi: a * Math.pow(p.mu / MU_SOL, 0.4), estado };
  }
  function sistemaSolar(modo, tablas) {
    const s = {};
    for (const n of ORDEN) s[n] = planeta(n, modo, tablas && tablas[n]);
    return s;
  }

  // ---------------- conicas
  function hohmann(r1, r2, mu = MU_SOL) {
    const at = 0.5 * (r1 + r2);
    const v1 = Math.sqrt(mu / r1), v2 = Math.sqrt(mu / r2);
    const vp = Math.sqrt(mu * (2 / r1 - 1 / at)), va = Math.sqrt(mu * (2 / r2 - 1 / at));
    return { a_t: at, e_t: Math.abs(r2 - r1) / (r1 + r2), v1, v2, v_peri: vp, v_apo: va, dv1: vp - v1, dv2: v2 - va,
             t_vuelo: Math.PI * Math.sqrt(at * at * at / mu) };
  }
  function sobrevuelo(vinf, rp, mu) {
    const e = 1 + rp * vinf * vinf / mu, delta = 2 * Math.asin(1 / e);
    return { e, delta, b: rp * Math.sqrt(1 + 2 * mu / (rp * vinf * vinf)), dv: 2 * vinf * Math.sin(delta / 2) };
  }
  function asintotas(r, v, mu) {
    const el = estadoAElementos(r, v, mu), e = el.e, vinf = Math.sqrt(2 * el.energia);
    const s = Math.sqrt(1 - 1 / (e * e)), c = -1 / e, Q = rotacion(el.Omega, el.i, el.omega);
    const di = aplicar(Q, [s, e + c, 0]), dout = aplicar(Q, [-s, e + c, 0]);
    return [mul(di, vinf / norm(di)), mul(dout, vinf / norm(dout))];
  }
  const longitud = (c, t) => { const R = c.estado(t)[0]; return Math.atan2(R[1], R[0]); };

  function ventanaHohmann(po, pd, tRef, dr) {
    const h = hohmann(po.a, pd.a + (dr || 0));
    const num = Math.PI + longitud(po, 0) - longitud(pd, 0) - pd.n * h.t_vuelo;
    const dn = pd.n - po.n;
    const k0 = Math.floor((tRef * dn - num) / (2 * Math.PI)) - 2;
    let t0 = Infinity;
    for (let k = k0; k < k0 + 6; k++) { const c = (num + 2 * Math.PI * k) / dn; if (c >= tRef && c < t0) t0 = c; }
    h.periodo_sinodico = 2 * Math.PI / Math.abs(dn);
    return [t0, h];
  }

  function biseccion(g, a, b, tol = 1e-3) {
    let ga = g(a);
    for (let k = 0; k < 100 && b - a > tol; k++) {
      const m = 0.5 * (a + b), gm = g(m);
      if ((gm > 0) === (ga > 0)) { a = m; ga = gm; } else b = m;
    }
    return 0.5 * (a + b);
  }

  function simular(P, t0, r0, v0, tFin, opc) {
    opc = opc || {};
    const dtMaxSol = opc.dtMaxSol || 2 * DIA, dtMaxPl = opc.dtMaxPlaneta || 6 * 3600, dtMin = 60, margen = 0.25;
    let t = t0, r = r0.slice(), v = v0.slice(), actual = null, vIn = null, esIn = null;
    const excl = new Set(opc.excluir || []);
    const out = { t: [], r: [], v: [], marco: [], energiaMarco: [], energiaSol: [], eventos: [] };
    const guardar = (t, r, v, act) => {
      let rh = r, vh = v, em;
      if (act === null) em = energia(r, v, MU_SOL);
      else { const [R, V] = P[act].estado(t); rh = add(r, R); vh = add(v, V); em = energia(r, v, P[act].mu); }
      out.t.push(t); out.r.push(rh); out.v.push(vh); out.marco.push(act || "sol");
      out.energiaMarco.push(em); out.energiaSol.push(energia(rh, vh, MU_SOL));
    };
    guardar(t, r, v, null);
    let pasos = 0;
    while (t < tFin - 1e-6 && pasos++ < 400000) {
      if (actual === null) {
        let dt = dtMaxSol;
        for (const nom in P) {
          const p = P[nom], [R, V] = p.estado(t), d = norm(sub(r, R));
          if (excl.has(nom)) { if (d > 1.05 * p.rSoi) excl.delete(nom); continue; }
          dt = Math.min(dt, margen * (d - p.rSoi) / Math.max(norm(sub(v, V)), 1e-3));
        }
        dt = Math.min(Math.max(dt, dtMin), dtMaxSol, tFin - t);
        const el = estadoAElementos(r, v, MU_SOL);
        const [r1, v1] = propagarKepler(r, v, MU_SOL, dt, el);
        let entra = null;
        for (const nom in P) {
          if (excl.has(nom)) continue;
          if (norm(sub(r1, P[nom].estado(t + dt)[0])) < P[nom].rSoi) { entra = nom; break; }
        }
        if (entra === null) { t += dt; r = r1; v = v1; guardar(t, r, v, null); continue; }
        const p = P[entra], ra = r, va = v, ta = t;
        const te = biseccion((tau) => norm(sub(propagarKepler(ra, va, MU_SOL, tau - ta, el)[0], p.estado(tau)[0])) - p.rSoi, t, t + dt);
        const [re, ve] = propagarKepler(r, v, MU_SOL, te - t, el);
        const [R, V] = p.estado(te);
        t = te; r = sub(re, R); v = sub(ve, V); actual = entra; vIn = v.slice(); esIn = energia(re, ve, MU_SOL);
        const elp = estadoAElementos(r, v, p.mu), rp = elp.a * (1 - elp.e);
        out.eventos.push({ tipo: "entrada", t, cuerpo: entra, datos: { v_rel: v.slice(), v_helio: ve, V_planeta: V, e: elp.e, rp, v_inf: Math.sqrt(Math.max(2 * elp.energia, 0)) } });
        guardar(t, r, v, actual);
        if (rp < p.radio && dot(r, v) < 0) { out.eventos.push({ tipo: "impacto", t, cuerpo: entra, datos: { rp } }); break; }
        if (elp.e < 1) out.eventos.push({ tipo: "captura", t, cuerpo: entra, datos: { e: elp.e } });
      } else {
        const p = P[actual];
        let dt = Math.min(Math.max(0.05 * norm(r) / norm(v), dtMin), dtMaxPl, tFin - t);
        const el = estadoAElementos(r, v, p.mu);
        const [r1, v1] = propagarKepler(r, v, p.mu, dt, el);
        if (dot(r, v) < 0 && dot(r1, v1) >= 0) {
          const tp = t - tiempoDesdePeriapsis(r, v, p.mu);
          const [rpv, vpv] = propagarKepler(r, v, p.mu, tp - t, el);
          out.eventos.push({ tipo: "periapsis", t: tp, cuerpo: actual, datos: { rp: norm(rpv), vp: norm(vpv), r_vec: rpv, v_vec: vpv } });
          if (opc.pararTrasPeriapsis) { t += dt; r = r1; v = v1; guardar(t, r, v, actual); break; }
        }
        if (norm(r1) > p.rSoi) {
          const ra = r, va = v, ta = t;
          const ts = biseccion((tau) => norm(propagarKepler(ra, va, p.mu, tau - ta, el)[0]) - p.rSoi, t, t + dt);
          const [rs, vs] = propagarKepler(r, v, p.mu, ts - t, el);
          const [R, V] = p.estado(ts), rh = add(rs, R), vh = add(vs, V);
          out.eventos.push({ tipo: "salida", t: ts, cuerpo: actual, datos: { v_rel_in: vIn, v_rel_out: vs, V_planeta: V, v_helio_out: vh,
            delta_soi: anguloEntre(vIn, vs), de_sol: energia(rh, vh, MU_SOL) - esIn } });
          guardar(ts, rs, vs, actual);
          excl.add(actual);
          t = ts; r = rh; v = vh; actual = null;
          guardar(t, r, v, null);
          continue;
        }
        t += dt; r = r1; v = v1; guardar(t, r, v, actual);
      }
    }
    out.de = (tipo, cuerpo) => out.eventos.filter((e) => e.tipo === tipo && (!cuerpo || e.cuerpo === cuerpo));
    return out;
  }

  function disenarHohmannSobrevuelo(s, origen, destino, rpObj, tRef, lado) {
    lado = lado || 1;
    const po = s[origen], pd = s[destino];
    const plan = (dr) => {
      const [t0, h] = ventanaHohmann(po, pd, tRef, dr);
      const [R, V] = po.estado(t0);
      return { t0, r0: R, v0: mul(V, h.v_peri / norm(V)), h };
    };
    const rpDe = (dr) => {
      const pl = plan(dr);
      const res = simular(s, pl.t0, pl.r0, pl.v0, pl.t0 + 1.2 * pl.h.t_vuelo, { excluir: [origen], pararTrasPeriapsis: true });
      const ent = res.de("entrada", destino);
      return ent.length ? ent[0].datos.rp : NaN;
    };
    const vinf = Math.abs(Math.sqrt(MU_SOL / pd.a) - hohmann(po.a, pd.a).v_apo);
    const dr0 = lado * sobrevuelo(vinf, rpObj, pd.mu).b;
    let x0 = dr0, x1 = 1.1 * dr0, f0 = rpDe(x0) - rpObj, f1 = rpDe(x1) - rpObj;
    for (let k = 0; k < 15 && !(Math.abs(f1) < 1e-4 * rpObj); k++) {
      const x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
      x0 = x1; f0 = f1; x1 = x2; f1 = rpDe(x1) - rpObj;
      if (!isFinite(f1)) break;
    }
    return Object.assign(plan(x1), { dr: x1, rp: f1 + rpObj, convergio: Math.abs(f1) < 1e-3 * rpObj });
  }

  const api = { UA, DIA, ANIO, MU_SOL, PLANETAS, ORDEN, rad, sub, add, mul, dot, cross, norm, anguloEntre,
    energia, periodo, keplerEliptica, keplerHiperbolica, anomaliaMedia, anomaliaVerdadera, rotacion,
    elementosAEstado, estadoAElementos, propagarKepler, planeta, sistemaSolar, hermite, hohmann, sobrevuelo,
    asintotas, ventanaHohmann, simular, disenarHohmannSobrevuelo, longitud };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else raiz.Orbitas = api;
})(typeof window !== "undefined" ? window : globalThis);
