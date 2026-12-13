<script setup>
import { computed, ref } from 'vue'
import { useData } from 'vitepress'
const { lang } = useData()
const zh = computed(() => lang.value.startsWith('zh'))
const q = ref(2)
const target = k => 1 + (k + q.value - 2) % 4
const x = i => 22 + 95 * i
</script>

<template>
  <figure class="mesh">
    <div class="choices" role="group" :aria-label="zh ? '动量转移索引' : 'Transfer index'">
      <span>{{ zh ? '转移索引' : 'Transfer index' }} q</span>
      <button v-for="i in 4" :key="i" type="button" :aria-pressed="q === i"
              @click="q = i">{{ i }}</button>
    </div>
    <svg viewBox="0 0 490 183" role="img" :aria-label="'kplusq[:, ' + q + '] = ' + [1,2,3,4].map(target).join(', ')">
      <text x="37" y="36">k</text>
      <text x="37" y="158">k + q</text>
      <g v-for="k in 4" :key="k" :class="{wrap: target(k) < k}">
        <path :d="'M'+x(k)+' 53 C'+x(k)+' 92 '+x(target(k))+' 90 '+x(target(k))+' 124'" />
        <polygon :points="(x(target(k))-5)+',122 '+(x(target(k))+5)+',122 '+x(target(k))+',131'" />
        <circle :cx="x(k)" cy="30" r="20" />
        <circle :cx="x(target(k))" cy="153" r="20" />
        <text :x="x(k)" y="37">{{ k }}</text>
        <text :x="x(target(k))" y="160">{{ target(k) }}</text>
      </g>
    </svg>
    <output>kplusq[:, {{ q }}] = [{{ [1,2,3,4].map(target).join(', ') }}]</output>
    <figcaption v-if="zh">网格有四个点，Γ 点的索引为 1。改变 q，观察哪些跃迁越过网格边界后折回（橙色）。</figcaption>
    <figcaption v-else>Four mesh points with Γ at index 1. Change q to see which transitions wrap across the boundary (orange).</figcaption>
  </figure>
</template>

<style scoped>
.mesh { max-width:510px; margin:1.6rem auto; --line:#386eaa; --cross:#b45b17 }
.dark .mesh { --line:#96bdff; --cross:#ffb575 }
.choices { display:flex; gap:.5rem; justify-content:center; align-items:center; font-size:.91rem }
button { border:1px solid var(--vp-c-divider); width:2rem; height:2rem; border-radius:6px }
button[aria-pressed=true] { background:var(--line); color:var(--vp-c-bg) }
svg { display:block; width:100%; margin:12px auto; font:21px Georgia,serif; text-anchor:middle }
text { fill:var(--vp-c-text-1) }
g { color:var(--line) }
.wrap { color:var(--cross) }
path, circle { stroke:currentColor; stroke-width:2; fill:none }
polygon { fill:currentColor }
output { font: .9rem var(--vp-font-family-mono); display:block; text-align:center }
figcaption { color:var(--vp-c-text-2); font-size:.92rem; line-height:1.6; margin-top:1rem }
</style>
