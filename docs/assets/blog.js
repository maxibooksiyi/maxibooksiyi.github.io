'use strict';

const $ = selector => document.querySelector(selector);
const content = $('#content');
const docs = new URL('docs/', document.baseURI);
const site = '马熙的技术博客';
const icons = {
  search: '<circle cx="10.5" cy="10.5" r="7"/><path d="m16 16 5 5"/>',
  moon: '<path d="M21 13A9 9 0 0 1 11 3a9 9 0 1 0 10 10Z"/>',
  sun: '<circle cx="12" cy="12" r="4"/><path d="M12 2v2m0 16v2M2 12h2m16 0h2M5 5l1.5 1.5m11 11L19 19M5 19l1.5-1.5m11-11L19 5"/>',
  github: '<path stroke="none" fill="currentColor" d="M12 .8a11.5 11.5 0 0 0-3.64 22.4c.58.1.79-.25.79-.56v-2.15c-3.21.69-3.89-1.36-3.89-1.36-.52-1.33-1.28-1.68-1.28-1.68-1.05-.72.08-.71.08-.71 1.16.08 1.77 1.19 1.77 1.19 1.03 1.76 2.7 1.25 3.36.95.1-.75.4-1.26.73-1.55-2.56-.29-5.25-1.28-5.25-5.7 0-1.26.45-2.29 1.19-3.1-.12-.29-.51-1.47.11-3.06 0 0 .97-.31 3.17 1.18a10.9 10.9 0 0 1 5.77 0c2.2-1.49 3.17-1.18 3.17-1.18.62 1.59.23 2.77.11 3.06.74.81 1.19 1.84 1.19 3.1 0 4.43-2.7 5.4-5.27 5.69.42.36.79 1.06.79 2.14v3.18c0 .31.21.67.79.56A11.5 11.5 0 0 0 12 .8Z"/>',
  arrow: '<path d="M4 12h16m-7-7 7 7-7 7"/>',
  date: '<rect x="3" y="5" width="18" height="16" rx="3"/><path d="M7 3v4m10-4v4M3 10h18"/>',
  folder: '<path d="M3 6a2 2 0 0 1 2-2h5l2 3h7a2 2 0 0 1 2 2v9a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2Z"/>'
};
const icon = name => `<svg class="icon" aria-hidden="true" viewBox="0 0 24 24">${icons[name]}</svg>`;
const md = markdownit({html:false});
const esc = md.utils.escapeHtml;
const encode = encodeURIComponent;
const decode = s => { try { return decodeURIComponent(s) } catch { return s } };
const unique = items => [...new Set(items)];
const mainTitle = title => `<h1>${esc(title)}</h1>`;
const empty = text => `<p class="status">${esc(text)}</p>`;
let posts = [];
let generation = 0;

async function read(url) {
  const response = await fetch(url);
  if (!response.ok) throw Error(`${response.status} ${url}`);
  return response.text();
}

// The Markdown table doubles as a readable index on GitHub.
async function catalog() {
  const table = document.createElement('template');
  table.innerHTML = md.render(await read(new URL('README.md', docs)));
  return [...table.content.querySelectorAll('tbody tr')].map(row => {
    const link = row.querySelector('td a');
    const [, date, category, tags, summary, cover] = [...row.cells].map(c => c.textContent.trim());
    const path = link?.getAttribute('href');
    if (!path?.startsWith('notes/') || !path.endsWith('.md')) throw Error('请检查文章索引中的链接');
    return {
      path: decode(path), url: new URL(path, docs), href: '#/' + path,
      title: link.textContent, date, category, summary,
      tags: tags.split(/[,、，]/).map(t => t.trim()).filter(Boolean),
      cover: cover ? new URL(cover, docs).href : ''
    };
  }).sort((a,b) => b.date.localeCompare(a.date));
}

function metadata(p) {
  const category = p.category ? `<a href="#/categories?category=${encode(p.category)}">${icon('folder')}${esc(p.category)}</a>` : '';
  return `<div class="meta">${category}
    <time>${icon('date')}${esc(p.date)}</time></div>`;
}
function tags(p) {
  if (!p.tags.length) return '';
  return `<div class="tags">${p.tags.map(tag => `<a href="#/categories?tag=${encode(tag)}">${esc(tag)}</a>`).join('')}</div>`;
}
function cards(list) {
  return list.map(p => `<article class="card">
    <div>${metadata(p)}<h2><a href="${esc(p.href)}">${esc(p.title)}</a></h2>
    ${p.summary ? `<p>${esc(p.summary)}</p>` : '<p data-excerpt="' + esc(p.href) + '"></p>'}${tags(p)}</div>
    ${p.cover ? `<img class="cover" alt="" loading="lazy" src="${esc(p.cover)}">` : ''}
  </article>`).join('') || empty('暂无文章');
}
function home() {
  content.innerHTML = `<section class="hero">
    <div class="wrap"><canvas aria-hidden="true"></canvas>
    <div class="intro"><div class="eyebrow">TECH NOTES</div>
    <h1>${site}<span>.</span></h1>
    <p>自主无人机 PX4 ROS SLAM 三维重建 路径规划</p>
    <div class="contacts" role="group" aria-label="联系方式与个人主页">
      <div>
        <a href="mailto:1372740910@qq.com"><svg class="icon mail" aria-hidden="true" viewBox="0 0 24 24"><path d="M4 4.5H20Q22 4.5 22 6.5V17.5Q22 19.5 20 19.5H4Q2 19.5 2 17.5V6.5Q2 4.5 4 4.5ZM3 6.5L12 13L21 6.5"/></svg>1372740910@qq.com</a>
        <button id="qq-group" type="button" title="复制群号" aria-label="复制 QQ 技术交流群群号 960668018"><svg class="icon group" aria-hidden="true" viewBox="0 0 24 24"><path d="M14.5 8a3.75 3.75 0 1 1-7.5 0a3.75 3.75 0 1 1 7.5 0M3.5 20c0-4.1 3.2-6 7.25-6S18 15.9 18 20M17 4.8c3.6 1 3.6 5.8 0 6.8M19 14.6Q22 16 22 19.5"/></svg>QQ技术交流群&nbsp; 960668018<svg class="icon copy" aria-hidden="true" viewBox="0 0 24 24"><path d="M10 8H19Q21 8 21 10V19Q21 21 19 21H10Q8 21 8 19V10Q8 8 10 8ZM15 5Q15 3 13 3H5Q3 3 3 5V13Q3 15 5 15"/></svg></button>
      </div>
      <div>
        <span class="profiles">
          <a href="https://blog.csdn.net/sinat_16643223" target="_blank" rel="noopener noreferrer"><svg class="icon blog" aria-hidden="true" viewBox="0 0 24 24"><path d="M3 4.5Q8 3 12 5.5Q16 3 21 4.5V19Q16 17.5 12 20Q8 17.5 3 19ZM12 5.5V20"/></svg>CSDN博客<svg class="icon arrow" aria-hidden="true" viewBox="0 0 24 24"><path d="M5 19L19 5M6 5H19V18"/></svg></a>
          <a href="https://space.bilibili.com/411814359" target="_blank" rel="noopener noreferrer"><svg class="icon tv" aria-hidden="true" viewBox="0 0 24 24"><path d="M7 2l4 4m6-4-4 4M5 6h14Q22 6 22 9V18Q22 21 19 21H5Q2 21 2 18V9Q2 6 5 6ZM8.5 12v3M15.5 12v3"/></svg>哔哩哔哩<svg class="icon arrow" aria-hidden="true" viewBox="0 0 24 24"><path d="M5 19L19 5M6 5H19V18"/></svg></a>
        </span>
        <span class="wechat">
          <svg class="icon" aria-hidden="true" viewBox="0 0 24 24"><path d="M7.6 16.2 4 18l.9-3.3A6 6 0 0 1 2 9.8C2 6 5.5 3 10 3c4.1 0 7.5 2.6 7.9 6M22 15c0 1.6-.8 3-2.1 4l.7 2.5-2.9-1.4c-.8.2-1.5.4-2.3.4C11.8 20.5 9 18 9 15s2.8-5.5 6.4-5.5C19.2 9.5 22 12 22 15Z"/><path stroke-linecap="round" stroke-width="2.2" d="M7.2 8.2h.01m5-.1h.01m1 5.9h.01m4.3 0h.01"/></svg>
          微信公众号：<span class="wechat-target">
            <button type="button" aria-label="诗晓涵SIG 公众号二维码" aria-expanded="false" aria-controls="wechat-card">诗晓涵SIG<svg class="icon qr-mark" aria-hidden="true" viewBox="0 0 24 24"><path d="M3 3h6v6H3zM15 3h6v6h-6zM3 15h6v6H3zM14 14h3v3h4v4m-7-3v3h3m4-8v1"/></svg></button>
            <span id="wechat-card" hidden><img src="docs/assets/wechat.jpg" width="172" height="172" alt="微信公众号「诗晓涵SIG」二维码"></span>
          </span>
        </span>
      </div>
      <span id="copy-status" role="status"></span>
    </div>
    </div></div>
    </section>
    <section class="wrap feed"><div class="row"><h2>最新文章</h2>
    <a href="#/archive">全部归档 ${icon('arrow')}</a></div>${cards(posts)}</section>`;
  $('#qq-group').onclick = async () => {
    const status = $('#copy-status');
    try {
      await navigator.clipboard.writeText('960668018');
      status.textContent = '已复制群号';
    } catch {
      status.textContent = '请手动复制群号 960668018';
    }
    setTimeout(() => status.textContent = '',1800);
  };
  const wechat = $('.wechat-target'), account = wechat.querySelector('button');
  account.onpointerenter = e => { if (e.pointerType === 'mouse') showWechat(true) };
  wechat.onpointerleave = e => { if (e.pointerType === 'mouse') showWechat(false) };
  account.onclick = e => showWechat(e.pointerType === 'mouse' || $('#wechat-card').hidden);
  account.onblur = () => showWechat(false);
  terrain();
}

function showWechat(open) {
  const card = $('#wechat-card');
  if (!card || card.hidden === !open) return;
  card.hidden = !open;
  $('.wechat-target button').setAttribute('aria-expanded', String(open));
}
document.addEventListener('pointerdown', e => {
  if (!e.target.closest('.wechat-target')) showWechat(false);
});

function archive() {
  const years = unique(posts.map(p => p.date.slice(0,4)));
  return mainTitle('文章归档') + years.map(year =>
    `<h2 class="year">${esc(year)}</h2>${posts.filter(p => p.date.startsWith(year)).map(p =>
      `<a class="entry" href="${esc(p.href)}"><time>${esc(p.date.slice(5))}</time>${esc(p.title)}</a>`
    ).join('')}`).join('');
}
function categories(params) {
  const category = params.get('category'), tag = params.get('tag');
  const choices = (label,key,values) => `<div class="filters"><b>${label}</b>${unique(values).map(v =>
    `<a class="${params.get(key) === v ? 'selected' : ''}" href="#/categories?${key}=${encode(v)}">${esc(v)}</a>`).join('')}</div>`;
  return mainTitle('文章分类') + choices('分类','category',posts.map(p => p.category).filter(Boolean)) +
    choices('标签','tag',posts.flatMap(p => p.tags)) +
    `<div class="row"><h2>${esc(category || tag || '全部文章')}</h2>${category || tag ? '<a href="#/categories">清除筛选 ×</a>' : ''}</div>` +
    cards(posts.filter(p => (!category || p.category === category) && (!tag || p.tags.includes(tag))));
}

const cache = new Map();
function source(post) {
  if (!cache.has(post)) cache.set(post,read(post.url).catch(error => {cache.delete(post); throw error}));
  return cache.get(post);
}
const EXCERPT_LENGTH = 100;

function excerpt(markdown, title) {
  const text = markdown.replace(/<!--[\s\S]*?-->/g, '').replace(/<img\b[^>]*>/gi, '');
  const tokens = md.parse(text.replace(/\$\$[\s\S]*?\$\$/g, ' '), {});
  let result = '';
  for (let i = 1; i < tokens.length; i++) {
    if (tokens[i-1].type !== 'paragraph_open' || tokens[i].type !== 'inline') continue;
    const paragraph = tokens[i].children.map(t => {
      if (t.type === 'text' || t.type === 'code_inline') return t.content;
      return t.type === 'softbreak' || t.type === 'hardbreak' ? ' ' : '';
    }).join('').replace(/\s+/g, ' ').trim();
    if (!paragraph || paragraph === title) continue;
    result += (result ? ' ' : '') + paragraph;
    if (Array.from(result).length > EXCERPT_LENGTH) break;
  }
  const chars = Array.from(result);
  return chars.length > EXCERPT_LENGTH ? chars.slice(0, EXCERPT_LENGTH).join('').trimEnd() + '…' : result;
}

// The homepage lists every title, but an automatic excerpt needs a Markdown request.
const excerptObserver = window.IntersectionObserver && new IntersectionObserver((entries, observer) => {
  const nearby = entries.filter(entry => entry.isIntersecting).map(entry => entry.target);
  nearby.forEach(el => observer.unobserve(el));
  if (nearby.length) fillExcerpts(nearby);
}, {rootMargin:'1000px 0px'});

async function fillExcerpts(pending) {
  const byHref = new Map(posts.map(p => [p.href, p]));
  while (pending.length && pending[0].isConnected) {
    await Promise.all(pending.splice(0, 4).map(async el => {
      const post = byHref.get(el.dataset.excerpt);
      if (!post) return;
      try {
        if (!post.summary) post.summary = excerpt(await source(post), post.title);
        el.textContent = post.summary;
        el.removeAttribute('data-excerpt');
      } catch {
        // Leave the title and link available if the Markdown request fails.
        el.hidden = true;
      }
    }));
  }
}

let reader;
function loadReader() {
  if (!reader) {
    for (const file of ['katex.min','styles/github.min','styles/github-dark.min']) {
      const style = document.createElement('link');
      style.rel = 'stylesheet';
      style.href = 'docs/assets/vendor/' + file + '.css';
      if (file.startsWith('styles/')) style.dataset.palette = file.includes('dark') ? 'dark' : 'light';
      document.head.append(style);
    }
    updateTheme();
    reader = Promise.all(['vendor/highlight.min','vendor/katex.min','reader'].map(file => new Promise((resolve,reject) => {
      const script = document.createElement('script');
      script.src = 'docs/assets/' + file + '.js';
      script.async = false;
      script.onload = resolve;
      script.onerror = reject;
      document.head.append(script);
    })));
  }
  return reader;
}
async function route() {
  const current = ++generation;
  excerptObserver?.disconnect();
  if (location.hash === '#/') {
    history.replaceState(history.state, '', location.pathname + location.search);
  }
  const [raw, query] = location.hash.slice(1).split('?');
  const path = decode(raw || '/').replace(/\/+$/, '') || '/';
  const params = new URLSearchParams(query);
  const post = posts.find(p => '/' + p.path === path || '/' + p.path.slice(0,-3) === path);
  document.querySelectorAll('nav a').forEach(a => {
    if ((a.hash || '#/') === '#' + path) a.setAttribute('aria-current','page');
    else a.removeAttribute('aria-current');
  });
  document.querySelectorAll('dialog[open]').forEach(d => d.close());
  window.scrollTo(0,0);
  content.focus({preventScroll:true});
  if (post) {
    document.title = post.title + ' · ' + site;
    content.innerHTML = '<div class="wrap status">正在读取文章…</div>';
    try {
      const [body] = await Promise.all([source(post), loadReader()]);
      if (generation !== current) return;
      renderArticle(post,body,params.get('id'));
    } catch (e) {
      if (generation !== current) return;
      console.error(e);
      content.innerHTML = `<div class="wrap status">文章加载失败。<a href="${esc(post.url.href)}">查看 Markdown 原文</a> · <a href="./">返回首页</a></div>`;
    }
  } else if (path === '/' || path === '/README.md') {
    document.title = site;
    home();
  } else {
    let html;
    if (path === '/archive') html = archive();
    else if (path === '/categories') html = categories(params);
    else if (path === '/about') html = mainTitle('关于我') + `<div class="prose">
      <p>你好，我是马熙。这里是我的技术笔记，主要是 自主无人机 PX4 ROS SLAM 三维重建 路径规划 等方面</p>
      <p><a href="#/archive">浏览文章归档 →</a></p><p><a href="https://github.com/maxibooksiyi">GitHub · @maxibooksiyi ↗</a></p></div>`;
    else html = mainTitle('没有找到这个页面') + '<a href="#/archive">前往文章归档 →</a>';
    content.innerHTML = `<section class="wrap page">${html}</section>`;
    document.title = $('h1').textContent + ' · ' + site;
  }
  const excerpts = [...content.querySelectorAll('[data-excerpt]')];
  if (excerptObserver && $('.feed')) {
    excerpts.forEach(el => excerptObserver.observe(el));
  } else if (excerpts.length) {
    fillExcerpts(excerpts);
  }
  document.querySelectorAll('.cover').forEach(img => img.onerror = () => img.remove());
  readingProgress();
}
function readingProgress() {
  const height = document.documentElement.scrollHeight - innerHeight;
  $('#progress').style.transform = `scaleX(${$('.prose-body') && height > 0 ? scrollY/height : 0})`;
  const links = document.querySelectorAll('.toc a');
  if (!links.length) return;
  let index = 0;
  document.querySelectorAll('.prose-body h2,.prose-body h3').forEach((h,i) => {
    if (h.getBoundingClientRect().top < 155) index = i;
  });
  links.forEach((a,i) => a.classList.toggle('selected', i === index));
}
window.addEventListener('scroll',readingProgress,{passive:true});

const dark = () => document.documentElement.dataset.theme === 'dark';
function updateTheme() {
  $('#theme').innerHTML = icon(dark() ? 'sun' : 'moon');
  $('#theme').title = dark() ? '使用浅色主题' : '使用深色主题';
  document.querySelectorAll('[data-palette]').forEach(s => s.media = s.dataset.palette === (dark() ? 'dark' : 'light') ? 'all' : 'not all');
  terrain();
}
$('#theme').onclick = () => {
  document.documentElement.dataset.theme = dark() ? 'light' : 'dark';
  try {localStorage.setItem('theme',document.documentElement.dataset.theme)} catch {}
  updateTheme();
};
$('.github').innerHTML = icon('github');
$('#find').insertAdjacentHTML('afterbegin',icon('search'));

const search = $('#search'), input = $('#search input'), results = $('#results');
let searchId = 0, timer;
async function searchPosts() {
  const id = ++searchId;
  const key = input.value.trim().toLowerCase();
  const matches = new Set();
  const remaining = [];
  for (const p of posts) {
    if ([p.title,p.category,p.summary,...p.tags].join(' ').toLowerCase().includes(key)) matches.add(p);
    else remaining.push(p);
  }
  function show(note) {
    results.innerHTML = [...matches].map(p => `<a href="${esc(p.href)}">${esc(p.title)}<small>${esc([p.date, p.category].filter(Boolean).join(' · '))}</small></a>`).join('') +
      (note ? empty(note) : matches.size ? '' : empty('没有匹配的文章'));
  }
  show(remaining.length ? '正在搜索正文…' : '');
  let failed = false;
  while (remaining.length && id === searchId) {
    await Promise.all(remaining.splice(0,4).map(async p => {
      try { if ((await source(p)).toLowerCase().includes(key)) matches.add(p) }
      catch { failed = true }
    }));
  }
  if (id === searchId) show(failed ? '部分正文未能加载' : '');
}
input.oninput = () => { ++searchId; clearTimeout(timer); timer = setTimeout(searchPosts,180) };
$('#find').onclick = () => { input.value = ''; search.showModal(); searchPosts() };
search.onclose = () => { ++searchId; clearTimeout(timer) };
search.onclick = e => { if (e.target === search || e.target.closest('a')) search.close() };
document.addEventListener('keydown',e => {
  if (e.key === 'Escape') showWechat(false);
  if (e.key === '/' && !$('dialog[open]') && !e.ctrlKey && !e.metaKey) {
    e.preventDefault(); $('#find').click();
  }
});
$('#viewer').onclick = () => $('#viewer').close();
window.addEventListener('resize', () => { terrain(); readingProgress() });

updateTheme();
catalog().then(data => {
  posts = data;
  window.addEventListener('hashchange',route);
  route();
}).catch(e => {
  console.error(e);
  content.innerHTML = '<div class="wrap status">未能读取文章目录，请检查 docs/README.md。请通过 HTTP 服务打开博客。</div>';
});
// Project a sampled height field onto the home banner.
function terrain() {
  const canvas = $('.hero canvas');
  if (!canvas) return;
  const ratio = Math.min(devicePixelRatio, 3);
  canvas.width = canvas.clientWidth * ratio;
  canvas.height = canvas.clientHeight * ratio;
  const ctx = canvas.getContext('2d');
  ctx.scale(canvas.width / 670, canvas.height / 300);
  const ink = dark() ? '104,166,255' : '33,103,240';
  const paper = dark() ? '19,33,57' : '242,248,255';
  const bell = (a,b) => Math.exp(-a*a-b*b);
  function point(i,j) {
    const x = i*10 - j*6 + 70;
    const h = 135*bell((i-36)/10,(j-15)/9) + 74*bell((i-21)/9,(j-25)/9)
      + 85*bell((i-53)/10,(j-25)/8) + 29*bell((i-15)/7,(j-7)/6);
    return [x, 126 + j*3.6 + i*.29 - h, h];
  }
  function line(points,stroke,width,fill) {
    ctx.beginPath();
    points.forEach(([x,y]) => ctx.lineTo(x,y));
    if (fill) { ctx.fillStyle = fill; ctx.fill() }
    ctx.strokeStyle = stroke;
    ctx.lineWidth = width;
    ctx.stroke();
  }
  for (let j=0;j<41;j++) {
    for (let i=0;i<88;i++) {
      const a = point(i,j), b = point(i+1,j), c = point(i+1,j+1), d = point(i,j+1);
      const alpha = Math.min(.85,(a[2]+25)/152) * Math.min(1,(41-j)/10) * Math.min(1,(j+1)/8);
      line([a,b,c,d,a],'rgba('+ink+','+alpha*.69+')',.64,'rgb('+paper+')');
      ctx.fillStyle = 'rgba('+ink+','+alpha*.13+')';
      ctx.fill();
    }
  }
}
