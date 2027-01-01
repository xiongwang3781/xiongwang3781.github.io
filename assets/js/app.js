(() => {
  'use strict';

  const UI = {
    en: {
      'nav.products': 'AIMER',
      'nav.research': 'Research',
      'nav.publications': 'Publications',
      'nav.grants': 'Grants',
      'nav.background': 'Background',
      'nav.wechat': 'WeChat',
      'wechat.kicker': 'RESEARCH OUTREACH',
      'wechat.title': 'Research Notes on WeChat',
      'wechat.description': 'My WeChat Official Account, sharing original research notes, geoscience and AI-assisted research workflows.',
      'wechat.articles': 'Selected articles',
      'wechat.article1': 'From 0.15 to 108 GPa: A Visual Guide to High-Temperature, High-Pressure Deformation Apparatuses ↗',
      'wechat.article2': 'Inside 18 Griggs Rock Deformation Laboratories Worldwide ↗',
      'wechat.scan': 'Scan with WeChat or save the QR code to follow.',
      'nav.cv': 'CV',
      'nav.cvFull': 'Public CV (A4 Printable)',
      'products.kicker': 'RESEARCH PLATFORM',
      'research.kicker': 'RESEARCH PROGRAM',
      'research.title': 'Research Focus & Methods',
      'research.subtitle': 'Connecting grain-scale laboratory observations and crystal plasticity physics to continental lithospheric rheology.',
      'publications.kicker': 'PEER-REVIEWED LITERATURE',
      'publications.title': 'Publications & Open Data',
      'publications.openDataTitle': 'Open Datasets, Supplementary Materials & Preprints',
      'grants.kicker': 'FUNDING & PROJECTS',
      'grants.title': 'Research Grants',
      'background.kicker': 'ACADEMIC RECORD',
      'background.title': 'Appointments, Education & Service',
      'background.openCv': 'Open Full Printable CV ↗',
      'modal.openNewTab': 'Open Fullscreen ↗',
      heroExplore: 'About AIMER ↓',
      heroCopyEmail: 'Copy Email',
      heroPublicCv: 'Public CV ↗',
      heroRequestCv: 'Request Full CV',
      fieldCaption: 'Field Geology & Lithospheric Mechanics',
      launch3d: 'Launch Interactive 3D Viewer',
      openFullscreen: 'Fullscreen ↗',
      inspectAnim: 'Inspect Full-Size Animation',
      inspectClick: 'Click to inspect ↗',
      launchClick: 'Click to launch 3D ↗',
      pubAll: 'All',
      pubFirst: 'First Author',
      pubCo: 'Co-authored',
      roleFirst: '1st Author',
      roleCo: 'Co-author',
      grantPi: 'Principal Investigator',
      grantCo: 'Co-Investigator',
      grantAll: 'All Grants',
      grantCode: 'Grant No.',
      appointments: 'Academic Appointments',
      education: 'Education',
      international: 'International Academic Experience',
      presentations: 'Selected Conference Presentations',
      honors: 'Honors & Awards',
      serviceTitle: 'Peer Review, Teaching & Fieldwork',
      reviewing: 'Journal Reviewer',
      teaching: 'Teaching',
      fieldwork: 'Fieldwork',
      emailCopied: 'Email copied: ',
      footerRights: 'Academic Homepage & Research Products',
      loadError: 'Unable to load JSON data files. Please preview via a local HTTP server (e.g., python -m http.server) or GitHub Pages.'
    },
    zh: {
      'nav.products': 'AIMER',
      'nav.research': '研究方向',
      'nav.publications': '学术论文',
      'nav.grants': '科研项目',
      'nav.background': '个人履历',
      'nav.wechat': '微信公众号',
      'wechat.kicker': '科研分享',
      'wechat.title': '微信公众号',
      'wechat.description': '我的原创科研公众号，分享地球科学研究、科研经验与 AI 辅助科研工作流。',
      'wechat.articles': '精选推文',
      'wechat.article1': '从 0.15 到 108 GPa，图解高温高压变形仪器 ↗',
      'wechat.article2': '走进全球 18 家 Griggs 流变实验室 ↗',
      'wechat.scan': '微信扫码关注，手机可长按保存二维码。',
      'nav.cv': '简历',
      'nav.cvFull': '公开简历（A4 可打印）',
      'products.kicker': '科研平台',
      'research.kicker': 'RESEARCH PROGRAM',
      'research.title': '研究方向与方法体系',
      'research.subtitle': '结合高温高压实验、显微构造分析与数值模拟，连接颗粒尺度变形机制与岩石圈动力学。',
      'publications.kicker': 'PEER-REVIEWED LITERATURE',
      'publications.title': '代表论文与开放数据',
      'publications.openDataTitle': '开放数据集、补充材料与预印本',
      'grants.kicker': 'FUNDING & PROJECTS',
      'grants.title': '主持与参与科研项目',
      'background.kicker': 'ACADEMIC RECORD',
      'background.title': '工作经历、教育背景与学术服务',
      'background.openCv': '查看完整可打印简历 ↗',
      'modal.openNewTab': '新标签全屏打开 ↗',
      heroExplore: '了解 AIMER ↓',
      heroCopyEmail: '复制邮箱',
      heroPublicCv: '在线简历 ↗',
      heroRequestCv: '邮件索取完整 CV',
      fieldCaption: '野外地质考察与岩石圈流变研究',
      launch3d: '启动交互式 3D 模型',
      openFullscreen: '全屏打开 ↗',
      inspectAnim: '放大查看高清动图',
      inspectClick: '点击放大查看 ↗',
      launchClick: '点击启动 3D 交互 ↗',
      pubAll: '全部论文',
      pubFirst: '第一作者',
      pubCo: '合作论文',
      roleFirst: '第一作者',
      roleCo: '合作作者',
      grantPi: '主持项目',
      grantCo: '参与项目',
      grantAll: '全部项目',
      grantCode: '项目编号',
      appointments: '工作经历',
      education: '教育背景',
      international: '国际学术交流与访学',
      presentations: '学术会议与报告',
      honors: '荣誉与奖励',
      serviceTitle: '期刊审稿、教学与野外考察',
      reviewing: '期刊审稿',
      teaching: '课程教学',
      fieldwork: '野外考察',
      emailCopied: '已复制邮箱：',
      footerRights: '个人学术主页与科研产品展示',
      loadError: '无法读取 JSON 数据文件。请通过本地 HTTP 服务（如 python -m http.server）或 GitHub Pages 预览。'
    }
  };

  const state = {
    lang: 'en',
    productCategory: 'all',
    pubFilter: 'all',
    grantFilter: 'pi',
    galleryActiveIndex: {},
    data: {
      profile: null,
      publications: null,
      products: null
    },
    modalMedia: {
      items: [],
      index: 0,
      title: '',
      badge: ''
    }
  };

  const t = (val) => {
    if (val == null) return '';
    if (typeof val === 'string') return val;
    return val[state.lang] ?? val.en ?? val.zh ?? '';
  };

  const ui = (key) => UI[state.lang][key] ?? UI.en[key] ?? key;

  const esc = (str) =>
    String(str ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');

  const isVideoSrc = (src) => /\.(mp4|webm|ogg)(\?.*)?$/i.test(String(src || ''));

  function renderVisualMedia(src, alt, poster) {
    if (isVideoSrc(src)) {
      const posterAttr = poster ? ` poster="${esc(poster)}"` : '';
      return `<video src="${esc(src)}"${posterAttr} autoplay loop muted playsinline preload="metadata" aria-label="${esc(alt)}"></video>`;
    }
    return `<img src="${esc(src)}" alt="${esc(alt)}" loading="lazy" />`;
  }

  function showToast(msg) {
    const el = document.getElementById('toast');
    el.textContent = msg;
    el.classList.add('is-visible');
    clearTimeout(showToast._timer);
    showToast._timer = setTimeout(() => el.classList.remove('is-visible'), 2200);
  }

  function applyStaticI18n() {
    document.documentElement.lang = state.lang === 'zh' ? 'zh-CN' : 'en';
    if (state.data.profile) {
      document.title = t(state.data.profile.meta.siteTitle);
      const brandName = document.getElementById('brand-name');
      if (brandName) brandName.textContent = t(state.data.profile.identity.name);
    }

    document.querySelectorAll('[data-i18n]').forEach((el) => {
      const key = el.getAttribute('data-i18n');
      el.textContent = ui(key);
    });

    document.querySelectorAll('.lang-btn').forEach((btn) => {
      const active = btn.getAttribute('data-lang') === state.lang;
      btn.classList.toggle('is-active', active);
      btn.setAttribute('aria-pressed', active ? 'true' : 'false');
    });
  }

  function renderHero() {
    const { identity, highlights } = state.data.profile;
    const idWrap = document.getElementById('hero-identity');
    const banner = document.getElementById('hero-banner');

    const keywords = identity.keywords[state.lang] || identity.keywords.en;
    const linksHtml = identity.links
      .map(
        (lnk) =>
          `<a href="${esc(lnk.href)}" target="_blank" rel="noopener noreferrer">${esc(t(lnk.label))} <span aria-hidden="true">↗</span></a>`
      )
      .join('');

    idWrap.innerHTML = `
      <div>
        <p class="hero-eyebrow">${esc(t(identity.eyebrow))}</p>
        <div class="hero-name-row">
          <h1 class="hero-name">${esc(t(identity.name))}</h1>
          <span class="hero-name-alt">${esc(t(identity.nameSecondary))}</span>
        </div>
        <p class="hero-role">${esc(t(identity.role))} · ${esc(t(identity.department))}</p>
        <p class="hero-affil">${esc(t(identity.institution))} · ${esc(t(identity.location))}</p>
        <p class="hero-summary">${esc(t(identity.summary))}</p>
        <div class="hero-keywords">
          ${keywords.map((k) => `<span class="tag">${esc(k)}</span>`).join('')}
        </div>
        <div class="hero-cta-row">
          <a href="#products" class="btn btn-primary">${esc(ui('heroExplore'))}</a>
          <button type="button" class="btn btn-outline" id="btn-copy-email">${esc(ui('heroCopyEmail'))}</button>
          <a href="${esc(identity.cv.publicUrl)}" class="btn btn-outline">${esc(ui('heroPublicCv'))}</a>
        </div>
        <div class="hero-links">
          <a href="mailto:${esc(identity.email)}">${esc(identity.email)}</a>
          ${linksHtml}
        </div>
      </div>

      <aside class="portrait-card">
        <div class="portrait-frame">
          <img src="${esc(identity.portrait)}" alt="${esc(t(identity.name))}" width="200" height="250" />
        </div>
        <div class="portrait-meta">
          <span>${esc(t(identity.location))}</span>
          <span>CUGW</span>
        </div>
      </aside>
    `;

    banner.innerHTML = `
      <div class="hero-photo-wrap">
        <picture>
          <source media="(max-width: 720px)" srcset="${esc(identity.heroImageMobile)}" />
          <img src="${esc(identity.heroImage)}" alt="${esc(ui('fieldCaption'))}" loading="eager" />
        </picture>
        <span class="hero-photo-caption">${esc(ui('fieldCaption'))}</span>
      </div>
      <div class="highlights-strip">
        ${highlights
          .map(
            (h) => `
          <div class="highlight-cell">
            <div class="highlight-top">
              <strong class="highlight-value">${esc(h.value)}</strong>
              <span class="highlight-unit">${esc(t(h.unit))}</span>
            </div>
            <p class="highlight-detail">${esc(t(h.detail))}</p>
          </div>
        `
          )
          .join('')}
      </div>
    `;

    const copyBtn = document.getElementById('btn-copy-email');
    if (copyBtn) {
      copyBtn.addEventListener('click', () => copyEmail(identity.email));
    }
  }

  function copyEmail(email) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(email).then(
        () => showToast(`${ui('emailCopied')}${email}`),
        () => showToast(email)
      );
    } else {
      showToast(email);
    }
  }

  function renderProducts() {
    const { categories, items } = state.data.products;
    const filterEl = document.getElementById('product-filters');
    const stageEl = document.getElementById('products-stage');

    filterEl.hidden = items.length <= 2;
    filterEl.innerHTML = categories
      .map((cat) => {
        const count =
          cat.id === 'all' ? items.length : items.filter((it) => it.category === cat.id).length;
        const active = state.productCategory === cat.id;
        return `
          <button type="button" class="filter-pill ${active ? 'is-active' : ''}" data-cat="${esc(cat.id)}" role="tab" aria-selected="${active}">
            <span>${esc(t(cat.label))}</span>
            <span class="filter-count">${count}</span>
          </button>
        `;
      })
      .join('');

    filterEl.querySelectorAll('.filter-pill').forEach((btn) => {
      btn.addEventListener('click', () => {
        state.productCategory = btn.getAttribute('data-cat');
        renderProducts();
      });
    });

    const filtered =
      state.productCategory === 'all'
        ? items
        : items.filter((it) => it.category === state.productCategory);

    const featured = filtered.filter((it) => it.featured);
    const secondary = filtered.filter((it) => !it.featured);

    const htmlParts = [];
    if (featured.length) {
      htmlParts.push(
        `<div class="product-featured-list">${featured
          .map((item, idx) => renderProductCard(item, true, idx % 2 === 1))
          .join('')}</div>`
      );
    }
    if (secondary.length) {
      htmlParts.push(
        `<div class="product-grid-secondary${secondary.length === 1 ? ' is-single' : ''}">${secondary
          .map((item) => renderProductCard(item, false, false))
          .join('')}</div>`
      );
    }

    stageEl.innerHTML = htmlParts.join('');
    bindProductInteractions(filtered);
  }

  function renderProductCard(item, isFeatured, mediaRight) {
    const classes = ['product-card'];
    if (isFeatured) classes.push('is-featured');
    if (item.type === 'external') classes.push('is-external');
    if (isFeatured && mediaRight) classes.push('media-right');
    if (item.previewPair && item.previewPair.length > 1) classes.push('has-pair');

    const tagsHtml = (item.tags || []).map((tg) => `<span class="tag tag-muted">${esc(tg)}</span>`).join('');
    const highlightsArr = item.highlights ? item.highlights[state.lang] || item.highlights.en : null;

    let visualHtml = '';
    if (item.type === 'interactive') {
      const innerVisual =
        item.previewPair && item.previewPair.length > 1
          ? `<div class="visual-pair">
              ${item.previewPair
                .map(
                  (p) => `
                <figure class="visual-pair-item">
                  ${renderVisualMedia(p.src, `${t(item.title)} — ${t(p.label)}`, p.poster)}
                  <figcaption class="visual-pair-caption">${esc(t(p.label))}</figcaption>
                </figure>
              `
                )
                .join('')}
            </div>`
          : renderVisualMedia(item.preview, t(item.title), item.poster);
      const hintText = item.launchHint ? t(item.launchHint) : ui('launchClick');
      visualHtml = `
        <div class="product-visual ${item.darkStage ? 'is-dark' : ''}">
          <div class="visual-frame ${item.previewPair && item.previewPair.length > 1 ? 'has-pair' : ''}" data-action="open-app" data-id="${esc(item.id)}" data-url="${esc(item.appUrl)}">
            <span class="visual-badge">${esc(t(item.badge))}</span>
            ${innerVisual}
            <span class="visual-expand-hint">${esc(hintText)}</span>
          </div>
        </div>
      `;
    } else if (item.type === 'external') {
      visualHtml = `
        <div class="product-visual">
          <div class="visual-frame">
            <span class="visual-badge">${esc(t(item.badge))}</span>
            ${renderVisualMedia(item.preview, t(item.title), item.poster)}
          </div>
        </div>
      `;
    } else if (item.type === 'gallery') {
      const activeIdx = state.galleryActiveIndex[item.id] ?? 0;
      const activeMedia = item.mediaItems[activeIdx] || item.mediaItems[0];
      const useDark = Boolean(activeMedia.darkStage ?? item.darkStage);
      visualHtml = `
        <div class="product-visual ${useDark ? 'is-dark' : ''}">
          <div class="visual-frame" data-action="open-gallery" data-id="${esc(item.id)}">
            <span class="visual-badge">${esc(t(item.badge))}</span>
            ${renderVisualMedia(activeMedia.src, t(activeMedia.label), activeMedia.poster || item.poster)}
            <span class="visual-expand-hint">${esc(ui('inspectClick'))}</span>
          </div>
          <div class="gallery-switcher" role="group" aria-label="Animation selector">
            ${item.mediaItems
              .map(
                (m, idx) => `
              <button type="button" class="gallery-tab ${idx === activeIdx ? 'is-active' : ''}" data-gallery-id="${esc(item.id)}" data-gallery-idx="${idx}">
                ${esc(t(m.label))}
              </button>
            `
              )
              .join('')}
          </div>
        </div>
      `;
    } else if (item.type === 'media') {
      visualHtml = `
        <div class="product-visual ${item.darkStage ? 'is-dark' : ''}">
          <div class="visual-frame" data-action="open-media" data-id="${esc(item.id)}">
            <span class="visual-badge">${esc(t(item.badge))}</span>
            ${renderVisualMedia(item.preview, t(item.title), item.poster)}
            <span class="visual-expand-hint">${esc(ui('inspectClick'))}</span>
          </div>
        </div>
      `;
    }

    let extraBodyHtml = '';
    if (highlightsArr && highlightsArr.length) {
      extraBodyHtml += `
        <ul class="product-bullets">
          ${highlightsArr.map((h) => `<li>${esc(h)}</li>`).join('')}
        </ul>
      `;
    }

    if (item.subApps && item.subApps.length) {
      extraBodyHtml += `
        <div class="subapp-row">
          ${item.subApps
            .map(
              (sub) => `
            <button type="button" class="subapp-chip" data-action="open-app" data-id="${esc(item.id)}" data-url="${esc(sub.url)}">
              ${esc(t(sub.label))}
            </button>
          `
            )
            .join('')}
        </div>
      `;
    }

    if (item.codeItems && item.codeItems.length) {
      extraBodyHtml += `
        <div class="code-list">
          ${item.codeItems
            .map(
              (c) => `
            <a class="code-row" href="${esc(c.href)}" target="_blank" rel="noopener noreferrer">
              <span>
                <span class="code-name">${esc(c.name)}</span>
                <span class="code-desc">${esc(t(c.desc))}</span>
              </span>
              <span class="code-arrow" aria-hidden="true">↗</span>
            </a>
          `
            )
            .join('')}
        </div>
      `;
    }

    const actions = [];
    if (item.type === 'interactive') {
      const primaryLabel = item.launchLabel ? t(item.launchLabel) : ui('launch3d');
      actions.push(
        `<button type="button" class="btn btn-primary btn-sm" data-action="open-app" data-id="${esc(item.id)}" data-url="${esc(item.appUrl)}">${esc(primaryLabel)}</button>`
      );
      actions.push(
        `<a href="${esc(item.appUrl)}" target="_blank" rel="noopener noreferrer" class="btn btn-outline btn-sm">${esc(ui('openFullscreen'))}</a>`
      );
    } else if (item.type === 'external') {
      actions.push(
        `<a href="${esc(item.appUrl)}" class="btn btn-primary btn-sm" target="_blank" rel="noopener noreferrer">${esc(t(item.launchLabel))} ↗</a>`
      );
    } else if (item.type === 'gallery') {
      actions.push(
        `<button type="button" class="btn btn-primary btn-sm" data-action="open-gallery" data-id="${esc(item.id)}">${esc(ui('inspectAnim'))}</button>`
      );
    } else if (item.type === 'media') {
      actions.push(
        `<button type="button" class="btn btn-primary btn-sm" data-action="open-media" data-id="${esc(item.id)}">${esc(ui('inspectAnim'))}</button>`
      );
    }

    if (item.links && item.links.length) {
      item.links.forEach((lnk) => {
        const isLocalHtml = lnk.href.endsWith('.html');
        if (isLocalHtml) {
          actions.push(
            `<button type="button" class="btn btn-outline btn-sm" data-action="open-app" data-id="${esc(item.id)}" data-url="${esc(lnk.href)}">${esc(t(lnk.label))}</button>`
          );
        } else {
          actions.push(
            `<a href="${esc(lnk.href)}" target="_blank" rel="noopener noreferrer" class="btn btn-outline btn-sm">${esc(t(lnk.label))} ↗</a>`
          );
        }
      });
    }

    return `
      <article class="${classes.join(' ')}" id="product-${esc(item.id)}">
        ${visualHtml}
        <div class="product-body">
          <div class="product-meta-top">
            <span class="product-type-pill">${esc(t(item.badge))}</span>
            <span class="product-year">${esc(item.year || '')}</span>
          </div>
          <h3 class="product-title">${esc(t(item.title))}</h3>
          <p class="product-summary">${esc(t(item.summary))}</p>
          ${extraBodyHtml}
          <div class="product-tags">${tagsHtml}</div>
          <div class="product-actions">${actions.join('')}</div>
        </div>
      </article>
    `;
  }

  function bindProductInteractions(items) {
    const byId = Object.fromEntries(items.map((it) => [it.id, it]));

    document.querySelectorAll('[data-gallery-id]').forEach((btn) => {
      btn.addEventListener('click', () => {
        const id = btn.getAttribute('data-gallery-id');
        const idx = Number(btn.getAttribute('data-gallery-idx'));
        state.galleryActiveIndex[id] = idx;
        renderProducts();
      });
    });

    document.querySelectorAll('[data-action="open-app"]').forEach((el) => {
      el.addEventListener('click', () => {
        const id = el.getAttribute('data-id');
        const url = el.getAttribute('data-url');
        const item = byId[id];
        if (item) openAppModal(item, url || item.appUrl);
      });
    });

    document.querySelectorAll('[data-action="open-gallery"]').forEach((el) => {
      el.addEventListener('click', () => {
        const id = el.getAttribute('data-id');
        const item = byId[id];
        if (!item) return;
        const startIdx = state.galleryActiveIndex[id] ?? 0;
        openMediaModal(item.mediaItems, startIdx, t(item.title), t(item.badge));
      });
    });

    document.querySelectorAll('[data-action="open-media"]').forEach((el) => {
      el.addEventListener('click', () => {
        const id = el.getAttribute('data-id');
        const item = byId[id];
        if (!item) return;
        openMediaModal(
          [{ label: item.title, src: item.preview, caption: item.summary }],
          0,
          t(item.title),
          t(item.badge)
        );
      });
    });
  }

  function renderResearch() {
    const grid = document.getElementById('research-grid');
    grid.innerHTML = state.data.profile.researchAreas
      .map(
        (area) => `
      <article class="research-card">
        <span class="research-index">${esc(area.index)}</span>
        <h3>${esc(t(area.title))}</h3>
        <p>${esc(t(area.summary))}</p>
        <div class="research-tags">
          ${area.tags.map((tg) => `<span class="tag tag-muted">${esc(tg)}</span>`).join('')}
        </div>
      </article>
    `
      )
      .join('');
  }

  function highlightWang(authors) {
    return esc(authors).replace(/(Wang,\s*X\.)/g, '<strong>$1</strong>');
  }

  function renderPublications() {
    const { papers, openOutputs } = state.data.publications;
    const filterEl = document.getElementById('pub-filters');
    const listEl = document.getElementById('pub-list');

    const firstCount = papers.filter((p) => p.role === 'first').length;
    const coCount = papers.filter((p) => p.role !== 'first').length;
    const tabs = [
      { id: 'all', label: ui('pubAll'), count: papers.length },
      { id: 'first', label: ui('pubFirst'), count: firstCount },
      { id: 'coauthor', label: ui('pubCo'), count: coCount }
    ];

    filterEl.innerHTML = tabs
      .map(
        (tab) => `
      <button type="button" class="filter-pill ${state.pubFilter === tab.id ? 'is-active' : ''}" data-pub="${tab.id}" role="tab" aria-selected="${state.pubFilter === tab.id}">
        <span>${esc(tab.label)}</span>
        <span class="filter-count">${tab.count}</span>
      </button>
    `
      )
      .join('');

    filterEl.querySelectorAll('.filter-pill').forEach((btn) => {
      btn.addEventListener('click', () => {
        state.pubFilter = btn.getAttribute('data-pub');
        renderPublications();
      });
    });

    const visible =
      state.pubFilter === 'all' ? papers : papers.filter((p) => p.role === state.pubFilter);

    listEl.innerHTML = visible
      .map((p) => {
        const journalFull = p.volume ? `${p.journal}, ${p.volume}` : p.journal;
        const doiHtml = p.doi
          ? `<a class="pub-doi" href="https://doi.org/${esc(p.doi)}" target="_blank" rel="noopener noreferrer">doi:${esc(p.doi)} ↗</a>`
          : '';
        return `
          <li class="pub-item">
            <div class="pub-year-col">
              <span class="pub-year">${esc(p.year)}</span>
              <span class="pub-role-badge ${p.role === 'first' ? '' : 'is-co'}">${esc(
                p.role === 'first' ? ui('roleFirst') : ui('roleCo')
              )}</span>
            </div>
            <div>
              <h3 class="pub-title">${esc(p.title)}</h3>
              <p class="pub-authors">${highlightWang(p.authors)}</p>
              <div class="pub-footer">
                <span class="pub-journal">${esc(journalFull)}</span>
                ${p.tier ? `<span class="pub-tier">${esc(p.tier)}</span>` : ''}
                ${doiHtml}
              </div>
            </div>
          </li>
        `;
      })
      .join('');

    const countEl = document.getElementById('open-outputs-count');
    const outList = document.getElementById('open-outputs-list');
    countEl.textContent = openOutputs.length;
    outList.innerHTML = openOutputs
      .map(
        (o) => `
      <div class="output-row">
        <div class="output-left">
          <span class="output-year">${esc(o.year)}</span>
          <span class="tag">${esc(t(o.type))}</span>
          <span>${esc(t(o.title))}</span>
        </div>
        <a class="pub-doi" href="https://doi.org/${esc(o.doi)}" target="_blank" rel="noopener noreferrer">${esc(o.doi)} ↗</a>
      </div>
    `
      )
      .join('');
  }

  function renderGrants() {
    const grants = state.data.profile.grants;
    const filterEl = document.getElementById('grant-filters');
    const gridEl = document.getElementById('grants-grid');

    const piCount = grants.filter((g) => g.roleType === 'pi').length;
    const coCount = grants.filter((g) => g.roleType === 'co').length;
    const tabs = [
      { id: 'pi', label: ui('grantPi'), count: piCount },
      { id: 'co', label: ui('grantCo'), count: coCount },
      { id: 'all', label: ui('grantAll'), count: grants.length }
    ];

    filterEl.innerHTML = tabs
      .map(
        (tab) => `
      <button type="button" class="filter-pill ${state.grantFilter === tab.id ? 'is-active' : ''}" data-grant="${tab.id}" role="tab" aria-selected="${state.grantFilter === tab.id}">
        <span>${esc(tab.label)}</span>
        <span class="filter-count">${tab.count}</span>
      </button>
    `
      )
      .join('');

    filterEl.querySelectorAll('.filter-pill').forEach((btn) => {
      btn.addEventListener('click', () => {
        state.grantFilter = btn.getAttribute('data-grant');
        renderGrants();
      });
    });

    const visible =
      state.grantFilter === 'all' ? grants : grants.filter((g) => g.roleType === state.grantFilter);

    gridEl.innerHTML = visible
      .map(
        (g) => `
      <article class="grant-card">
        <div class="grant-top">
          <span class="grant-period">${esc(g.period)}</span>
          <span class="status-pill is-${esc(g.status)}">${esc(t(g.statusLabel))}</span>
        </div>
        <p class="grant-funder">${esc(t(g.funder))}</p>
        <h3 class="grant-title">${esc(t(g.title))}</h3>
        <div class="grant-meta">
          <span>${esc(t(g.role))}</span>
          ${g.grantId ? `<span>${esc(ui('grantCode'))}: ${esc(g.grantId)}</span>` : ''}
        </div>
      </article>
    `
      )
      .join('');
  }

  function renderBackground() {
    const p = state.data.profile;
    const cols = document.getElementById('bio-columns');
    const dossiers = document.getElementById('dossier-grid');

    cols.innerHTML = `
      <div class="bio-panel">
        <h3>${esc(ui('appointments'))}</h3>
        <div class="timeline-list">
          ${p.appointments
            .map(
              (a) => `
            <div class="timeline-item">
              <span class="timeline-period">${esc(state.lang === 'zh' && a.periodZh ? a.periodZh : a.period)}</span>
              <span class="timeline-title">${esc(t(a.title))}</span>
              <span class="timeline-org">${esc(t(a.org))}</span>
            </div>
          `
            )
            .join('')}
        </div>
      </div>

      <div class="bio-panel">
        <h3>${esc(ui('education'))}</h3>
        <div class="timeline-list">
          ${p.education
            .map(
              (e) => `
            <div class="timeline-item">
              <span class="timeline-period">${esc(e.period)}</span>
              <span class="timeline-title">${esc(t(e.title))}</span>
              <span class="timeline-org">${esc(t(e.org))}</span>
            </div>
          `
            )
            .join('')}
        </div>

        <h3 class="bio-subhead">${esc(ui('international'))}</h3>
        <div class="timeline-list">
          ${p.international
            .map(
              (item) => `
            <div class="timeline-item">
              <span class="timeline-period">${esc(item.period)}</span>
              <span class="timeline-title">${esc(t(item.place))}</span>
              <span class="timeline-org">${esc(t(item.role))}</span>
            </div>
          `
            )
            .join('')}
        </div>
      </div>
    `;

    dossiers.innerHTML = `
      <details class="dossier-card" open>
        <summary>
          <span>${esc(ui('serviceTitle'))}</span>
          <span class="count-pill">3</span>
        </summary>
        <div class="dossier-body">
          <div>
            <strong>${esc(ui('reviewing'))}:</strong> ${esc(p.service.reviewJournals.join(' · '))}
          </div>
          <div>
            <strong>${esc(ui('teaching'))}:</strong>
            ${p.service.teaching.map((tc) => `${esc(t(tc.course))} (${esc(t(tc.detail))})`).join('; ')}
          </div>
          <div>
            <strong>${esc(ui('fieldwork'))}:</strong> ${esc(t(p.service.fieldworkHighlight))}
          </div>
        </div>
      </details>

      <details class="dossier-card" open>
        <summary>
          <span>${esc(ui('honors'))}</span>
          <span class="count-pill">${p.honors.length}</span>
        </summary>
        <div class="dossier-body">
          ${p.honors
            .map(
              (h) => `
            <div class="dossier-row short-col">
              <span class="dossier-date">${esc(h.year)}</span>
              <div>${esc(t(h.text))}</div>
            </div>
          `
            )
            .join('')}
        </div>
      </details>

      <details class="dossier-card dossier-wide">
        <summary>
          <span>${esc(ui('presentations'))}</span>
          <span class="count-pill">${p.presentations.length}</span>
        </summary>
        <div class="dossier-body">
          ${p.presentations
            .map(
              (pr) => `
            <div class="dossier-row short-col">
              <span class="dossier-date">${esc(pr.year)}</span>
              <div><span class="tag" style="margin-right:6px;">${esc(pr.type)}</span>${esc(pr.text)}</div>
            </div>
          `
            )
            .join('')}
        </div>
      </details>
    `;
  }

  function renderFooter() {
    const { identity } = state.data.profile;
    const footer = document.getElementById('footer-inner');
    footer.innerHTML = `
      <div>
        <div class="footer-name">${esc(t(identity.name))}</div>
        <p class="footer-sub">${esc(t(identity.institution))} · ${esc(ui('footerRights'))} · &copy; 2026</p>
      </div>
      <div class="footer-links">
        <a href="mailto:${esc(identity.email)}">${esc(identity.email)}</a>
        <a href="${esc(identity.cv.publicUrl)}">${esc(ui('heroPublicCv'))}</a>
        <a href="${esc(identity.cv.requestMailto)}">${esc(ui('heroRequestCv'))}</a>
        ${identity.links
          .map(
            (lnk) =>
              `<a href="${esc(lnk.href)}" target="_blank" rel="noopener noreferrer">${esc(t(lnk.label))}</a>`
          )
          .join('')}
      </div>
    `;
  }

  /* ==========================================================================
     Interactive Modals
     ========================================================================== */

  function openAppModal(item, url) {
    const modal = document.getElementById('app-modal');
    const iframe = document.getElementById('app-modal-iframe');
    const titleEl = document.getElementById('app-modal-title');
    const badgeEl = document.getElementById('app-modal-badge');
    const extEl = document.getElementById('app-modal-external');
    const subWrap = document.getElementById('app-modal-subapps');

    badgeEl.textContent = item.modalBadge ? t(item.modalBadge) : '3D STUDIO';
    titleEl.textContent = t(item.title);
    iframe.src = url;
    extEl.href = url;

    if (item.subApps && item.subApps.length) {
      subWrap.innerHTML = item.subApps
        .map(
          (sub) => `
        <button type="button" class="modal-subapp-btn ${sub.url === url ? 'is-active' : ''}" data-suburl="${esc(sub.url)}">
          ${esc(t(sub.label))}
        </button>
      `
        )
        .join('');

      subWrap.querySelectorAll('.modal-subapp-btn').forEach((btn) => {
        btn.addEventListener('click', () => {
          const nextUrl = btn.getAttribute('data-suburl');
          iframe.src = nextUrl;
          extEl.href = nextUrl;
          subWrap.querySelectorAll('.modal-subapp-btn').forEach((b) => {
            b.classList.toggle('is-active', b === btn);
          });
        });
      });
    } else {
      subWrap.innerHTML = '';
    }

    modal.hidden = false;
    document.body.classList.add('modal-open');
    document.getElementById('app-modal-close').focus();
  }

  function closeAppModal() {
    const modal = document.getElementById('app-modal');
    const iframe = document.getElementById('app-modal-iframe');
    if (modal.hidden) return;
    modal.hidden = true;
    iframe.src = 'about:blank';
    document.body.classList.remove('modal-open');
  }

  function openMediaModal(mediaItems, startIndex, title, badge) {
    state.modalMedia = {
      items: mediaItems,
      index: startIndex,
      title,
      badge
    };
    const modal = document.getElementById('media-modal');
    document.getElementById('media-modal-title').textContent = title;
    document.getElementById('media-modal-badge').textContent = badge || 'MEDIA';
    updateMediaModalView();
    modal.hidden = false;
    document.body.classList.add('modal-open');
    document.getElementById('media-modal-close').focus();
  }

  function updateMediaModalView() {
    const { items, index } = state.modalMedia;
    const current = items[index] || items[0];
    const stage = document.getElementById('media-modal-stage');
    const img = document.getElementById('media-modal-img');
    const vid = document.getElementById('media-modal-video');
    const cap = document.getElementById('media-modal-caption');
    const tabs = document.getElementById('media-modal-tabs');
    const prevBtn = document.getElementById('media-prev');
    const nextBtn = document.getElementById('media-next');

    stage.classList.toggle('is-dark', Boolean(current.darkStage));

    if (isVideoSrc(current.src)) {
      img.hidden = true;
      img.src = '';
      vid.hidden = false;
      vid.poster = current.poster || '';
      vid.src = current.src;
      vid.play().catch(() => {});
    } else {
      vid.pause();
      vid.hidden = true;
      vid.removeAttribute('src');
      img.hidden = false;
      img.src = current.src;
      img.alt = t(current.label);
    }

    cap.textContent = t(current.caption);

    const hasMultiple = items.length > 1;
    prevBtn.hidden = !hasMultiple;
    nextBtn.hidden = !hasMultiple;

    if (hasMultiple) {
      tabs.innerHTML = items
        .map(
          (m, idx) => `
        <button type="button" class="modal-subapp-btn ${idx === index ? 'is-active' : ''}" data-midx="${idx}">
          ${esc(t(m.label))}
        </button>
      `
        )
        .join('');
      tabs.querySelectorAll('.modal-subapp-btn').forEach((btn) => {
        btn.addEventListener('click', () => {
          state.modalMedia.index = Number(btn.getAttribute('data-midx'));
          updateMediaModalView();
        });
      });
    } else {
      tabs.innerHTML = '';
    }
  }

  function closeMediaModal() {
    const modal = document.getElementById('media-modal');
    if (modal.hidden) return;
    modal.hidden = true;
    const img = document.getElementById('media-modal-img');
    const vid = document.getElementById('media-modal-video');
    img.src = '';
    img.hidden = true;
    vid.pause();
    vid.removeAttribute('src');
    vid.hidden = true;
    document.body.classList.remove('modal-open');
  }

  function renderAll() {
    applyStaticI18n();
    renderHero();
    renderProducts();
    renderResearch();
    renderPublications();
    renderGrants();
    renderBackground();
    renderFooter();
  }

  function setupGlobalEvents() {
    document.querySelectorAll('.lang-btn').forEach((btn) => {
      btn.addEventListener('click', () => {
        const nextLang = btn.getAttribute('data-lang');
        if (nextLang !== state.lang) {
          state.lang = nextLang;
          try {
            localStorage.setItem('xw-homepage-lang', nextLang);
          } catch (_) {}
          renderAll();
        }
      });
    });

    const menuToggle = document.getElementById('menu-toggle');
    const mobileNav = document.getElementById('mobile-nav');
    menuToggle.addEventListener('click', () => {
      const expanded = menuToggle.getAttribute('aria-expanded') === 'true';
      menuToggle.setAttribute('aria-expanded', String(!expanded));
      mobileNav.hidden = expanded;
    });
    mobileNav.querySelectorAll('a').forEach((a) => {
      a.addEventListener('click', () => {
        menuToggle.setAttribute('aria-expanded', 'false');
        mobileNav.hidden = true;
      });
    });

    document.getElementById('app-modal-close').addEventListener('click', closeAppModal);
    document.getElementById('app-modal').addEventListener('click', (e) => {
      if (e.target.id === 'app-modal') closeAppModal();
    });

    document.getElementById('media-modal-close').addEventListener('click', closeMediaModal);
    document.getElementById('media-modal').addEventListener('click', (e) => {
      if (e.target.id === 'media-modal') closeMediaModal();
    });
    document.getElementById('media-prev').addEventListener('click', () => {
      const n = state.modalMedia.items.length;
      state.modalMedia.index = (state.modalMedia.index - 1 + n) % n;
      updateMediaModalView();
    });
    document.getElementById('media-next').addEventListener('click', () => {
      const n = state.modalMedia.items.length;
      state.modalMedia.index = (state.modalMedia.index + 1) % n;
      updateMediaModalView();
    });

    window.addEventListener('keydown', (e) => {
      if (e.key === 'Escape') {
        closeAppModal();
        closeMediaModal();
      } else if (!document.getElementById('media-modal').hidden && state.modalMedia.items.length > 1) {
        if (e.key === 'ArrowRight') {
          state.modalMedia.index = (state.modalMedia.index + 1) % state.modalMedia.items.length;
          updateMediaModalView();
        } else if (e.key === 'ArrowLeft') {
          const n = state.modalMedia.items.length;
          state.modalMedia.index = (state.modalMedia.index - 1 + n) % n;
          updateMediaModalView();
        }
      }
    });

    // Active nav scroll spy
    const sections = ['products', 'research', 'publications', 'grants', 'background', 'wechat'];
    const navLinks = Object.fromEntries(
      sections.map((id) => [id, document.querySelector(`.site-nav a[data-nav="${id}"]`)])
    );
    if ('IntersectionObserver' in window) {
      const observer = new IntersectionObserver(
        (entries) => {
          entries.forEach((entry) => {
            if (entry.isIntersecting) {
              sections.forEach((id) => {
                navLinks[id]?.classList.toggle('is-active', id === entry.target.id);
              });
            }
          });
        },
        { rootMargin: '-25% 0px -60% 0px' }
      );
      sections.forEach((id) => {
        const el = document.getElementById(id);
        if (el) observer.observe(el);
      });
    }
  }

  async function init() {
    try {
      const saved = localStorage.getItem('xw-homepage-lang');
      if (saved === 'zh' || saved === 'en') {
        state.lang = saved;
      } else {
        // The lab and homepage share the first visit's language, too.
        localStorage.setItem('xw-homepage-lang', state.lang);
      }
    } catch (_) {}

    setupGlobalEvents();

    try {
      const [profile, publications, products] = await Promise.all([
        fetch('data/profile.json?v=aimer-lab4').then((r) => {
          if (!r.ok) throw new Error('profile.json');
          return r.json();
        }),
        fetch('data/publications.json').then((r) => {
          if (!r.ok) throw new Error('publications.json');
          return r.json();
        }),
        fetch('data/products.json?v=aimer-lab10').then((r) => {
          if (!r.ok) throw new Error('products.json');
          return r.json();
        })
      ]);

      state.data = { profile, publications, products };
      renderAll();
    } catch (err) {
      console.error('Failed to load site data:', err);
      document.getElementById('hero-identity').innerHTML = `
        <div style="padding:24px;border:1px solid #d8e3e7;border-radius:12px;background:#f4f7f8;">
          <strong>Data load notice:</strong> ${esc(ui('loadError'))}
        </div>
      `;
    }
  }

  init();
})();
