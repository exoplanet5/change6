// Screen-space wide lines with a time window, after cislunar-eye web/scene/trailMaterial.js (itself a fork of the
// three r170 LineMaterial): one instanced quad per segment, each vertex carrying its sample time (days).  The
// window [now - past, now + future], the fade along the past part and the dashes run on the GPU, so playback
// uploads nothing.  Dashes are tied to time (uDash days per cycle), which keeps them fixed on the path.
import * as THREE from 'three';

const vertexShader = /* glsl */`
uniform float linewidth;
uniform vec2 resolution;
uniform float uNow;
attribute vec3 instanceStart;
attribute vec3 instanceEnd;
attribute vec2 instanceTime;
attribute vec2 instanceInfo;
varying vec2 vUv;
varying float vT;
varying vec2 vInfo;

void trimSegment( const in vec4 start, inout vec4 end ) {
  float a = projectionMatrix[ 2 ][ 2 ];
  float b = projectionMatrix[ 3 ][ 2 ];
  float nearEstimate = - 0.5 * b / a;
  float alpha = ( nearEstimate - start.z ) / ( end.z - start.z );
  end.xyz = mix( start.xyz, end.xyz, alpha );
}

void main() {
  vT = ( position.y < 0.5 ) ? instanceTime.x : instanceTime.y;
  vUv = uv; vInfo = instanceInfo;
  float aspect = resolution.x / resolution.y;
  vec4 start = modelViewMatrix * vec4( instanceStart, 1.0 );
  vec4 end = modelViewMatrix * vec4( instanceEnd, 1.0 );
  if ( start.z < 0.0 && end.z >= 0.0 ) trimSegment( start, end );
  else if ( end.z < 0.0 && start.z >= 0.0 ) trimSegment( end, start );
  vec4 clipStart = projectionMatrix * start;
  vec4 clipEnd = projectionMatrix * end;
  vec3 ndcStart = clipStart.xyz / clipStart.w;
  vec3 ndcEnd = clipEnd.xyz / clipEnd.w;
  vec2 dir = ndcEnd.xy - ndcStart.xy;
  dir.x *= aspect;
  dir = length( dir ) > 0.0 ? normalize( dir ) : vec2( 1.0, 0.0 );
  vec2 offset = vec2( dir.y, - dir.x );
  dir.x /= aspect;
  offset.x /= aspect;
  if ( position.x < 0.0 ) offset *= - 1.0;
  if ( position.y < 0.0 ) offset += - dir;
  else if ( position.y > 1.0 ) offset += dir;
  float future = 0.5 * ( instanceTime.x + instanceTime.y ) > uNow ? 1.0 : 0.0;
  offset *= linewidth * mix( 1.0, 0.7, future );
  offset /= resolution.y;
  vec4 clip = ( position.y < 0.5 ) ? clipStart : clipEnd;
  offset *= clip.w;
  clip.xy += offset;
  gl_Position = clip;
}`;

const fragmentShader = /* glsl */`
uniform float uNow;
uniform float uPast;
uniform float uFuture;
uniform float uTail;
uniform float uFutureAlpha;
uniform float uDash;
uniform float opacity;
uniform vec3 uColor[ 5 ];
varying vec2 vUv;
varying float vT;
varying vec2 vInfo;

void main() {
  if ( abs( vUv.y ) > 1.0 ) discard;      // no caps: neighbours overlap and would show as beads on a translucent line
  float age = uNow - vT;
  if ( age > uPast || - age > uFuture ) discard;
  float alpha = age >= 0.0 ? mix( 1.0, uTail, clamp( age / max( uPast, 1e-6 ), 0.0, 1.0 ) ) : uFutureAlpha;
  if ( vInfo.y > 0.5 && fract( vT / uDash ) > 0.55 ) discard;
  int k = int( vInfo.x + 0.5 );
  gl_FragColor = vec4( uColor[ k ], alpha * opacity );
  #include <colorspace_fragment>
}`;

export class FatLine {
  // colors: up to 5 CSS colours, indexed by the per-segment colour index.
  constructor(capacity, colors, opts = {}) {
    const g = this.geometry = new THREE.InstancedBufferGeometry();
    g.setIndex([0, 2, 1, 2, 3, 1, 2, 4, 3, 4, 5, 3, 4, 6, 5, 6, 7, 5]);
    g.setAttribute('position', new THREE.Float32BufferAttribute([-1, 2, 0, 1, 2, 0, -1, 1, 0, 1, 1, 0, -1, 0, 0, 1, 0, 0, -1, -1, 0, 1, -1, 0], 3));
    g.setAttribute('uv', new THREE.Float32BufferAttribute([-1, 2, 1, 2, -1, 1, 1, 1, -1, -1, 1, -1, -1, -2, 1, -2], 2));
    const attr = (name, size) => {
      const a = new THREE.InstancedBufferAttribute(new Float32Array(Math.max(1, capacity) * size), size);
      a.setUsage(THREE.DynamicDrawUsage); g.setAttribute(name, a); return a;
    };
    this.a = { start: attr('instanceStart', 3), end: attr('instanceEnd', 3), time: attr('instanceTime', 2), info: attr('instanceInfo', 2) };
    g.instanceCount = 0; this.capacity = capacity;
    const cols = Array.from({ length: 5 }, (_, i) => new THREE.Color(colors[Math.min(i, colors.length - 1)]));
    this.material = new THREE.ShaderMaterial({
      uniforms: { linewidth: { value: opts.width ?? 2 }, resolution: { value: new THREE.Vector2(1, 1) }, uNow: { value: 0 },
        uPast: { value: opts.past ?? 1e9 }, uFuture: { value: opts.future ?? 1e9 }, uTail: { value: opts.tail ?? 1 },
        uFutureAlpha: { value: opts.futureAlpha ?? 1 }, uDash: { value: opts.dash ?? 0.4 }, opacity: { value: opts.opacity ?? 1 },
        uColor: { value: cols } },
      vertexShader, fragmentShader, transparent: true, depthWrite: false,
    });
    this.mesh = new THREE.Mesh(g, this.material); this.mesh.frustumCulled = false; this.mesh.renderOrder = opts.order ?? 2;
  }
  get u() { return this.material.uniforms; }
  // pts: flat n x 3 (scene units); times: n (days) or null; info(i) -> [colour index, dashed 0/1] for segment i -> i+1.
  set(pts, n, times, info) {
    const m = Math.min(this.capacity, Math.max(0, n - 1)), { start, end, time, info: inf } = this.a;
    for (let i = 0; i < m; i++) {
      start.array.set(pts.subarray ? pts.subarray(3 * i, 3 * i + 3) : pts.slice(3 * i, 3 * i + 3), 3 * i);
      end.array.set(pts.subarray ? pts.subarray(3 * i + 3, 3 * i + 6) : pts.slice(3 * i + 3, 3 * i + 6), 3 * i);
      time.array[2 * i] = times ? times[i] : 0; time.array[2 * i + 1] = times ? times[i + 1] : 0;
      const q = info ? info(i) : [0, 0]; inf.array[2 * i] = q[0]; inf.array[2 * i + 1] = q[1];
    }
    this.geometry.instanceCount = m;
    for (const a of Object.values(this.a)) { a.clearUpdateRanges(); a.addUpdateRange(0, Math.max(1, m) * a.itemSize); a.needsUpdate = true; }
  }
}
