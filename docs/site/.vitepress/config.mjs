import { defineConfig } from 'vitepress'

function locale(zh) {
  const path = zh ? '/periodic/zh/' : '/periodic/en/'
  const link = (slug, cn, en) => ({ text: zh ? cn : en, link: path + slug })
  return {
    lang: zh ? 'zh-CN' : 'en',
    themeConfig: {
      nav: [link('', '周期体系', 'Periodic systems'), link('reference/api/', '接口', 'API')],
      sidebar: [
        link('getting_started/', 'Γ 点上的两个轨道', 'Two orbitals at Γ'),
        link('guide/mesh/', '动量转移与密度拟合', 'Momentum transfer and DF'),
        link('guide/thermal/', '热迹与填充数', 'Thermal traces and filling'),
        link('guide/response/', '力与应力', 'Forces and stress'),
        link('reference/validation/', '数值验证', 'Validation'),
        link('reference/api/', 'API 参考', 'API reference')
      ]
    }
  }
}

export default defineConfig({
  title: 'OpathPeriodic.jl',
  markdown: { math: true },
  locales: {
    root: { ...locale(true) },
    'periodic/en': { ...locale(false) }
  },
  themeConfig: { search: { provider: 'local' } }
})
