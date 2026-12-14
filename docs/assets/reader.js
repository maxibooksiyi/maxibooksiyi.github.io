'use strict';

const articleMd = markdownit({
  html: false,
  highlight(code, lang) {
    if (lang && hljs.getLanguage(lang)) return hljs.highlight(code,{language:lang}).value;
    return esc(code);
  }
});

// Skip standalone author comments without enabling HTML or changing fenced code.
articleMd.block.ruler.before('html_block','comment',(state,start,end,silent) => {
  const pos = state.bMarks[start] + state.tShift[start];
  if (!state.src.startsWith('<!--',pos)) return false;
  const close = state.src.indexOf('-->',pos + 4);
  if (close < 0 || close >= state.eMarks[end-1]) return false;
  let last = start;
  while (last < end && state.eMarks[last] < close + 3) last++;
  if (last >= end || state.src.slice(close + 3,state.eMarks[last]).trim()) return false;
  if (!silent) state.line = last + 1;
  return true;
},{alt:['paragraph']});

// Parse math before Markdown can consume backslashes or underscores.
articleMd.inline.ruler.before('escape','math',(state,silent) => {
  const start = state.pos;
  if (state.src[start] !== '$') return false;
  const delimiter = state.src.startsWith('$$',start) ? '$$' : '$';
  const from = start + delimiter.length;
  let end = state.src.indexOf(delimiter,from);
  while (end >= 0 && state.src[end-1] === '\\') end = state.src.indexOf(delimiter,end+1);
  if (end <= from || end >= state.posMax) return false;
  if (!silent) {
    const token = state.push('math','',0);
    token.content = state.src.slice(from,end);
    token.markup = delimiter;
  }
  state.pos = end + delimiter.length;
  return true;
});
articleMd.renderer.rules.math = (tokens,i) => katex.renderToString(tokens[i].content,{
  displayMode:tokens[i].markup === '$$',throwOnError:false,trust:false,maxSize:30
});

function prepareCode(body) {
  for (const pre of body.querySelectorAll('pre')) {
    const code = pre.querySelector('code');
    const label = code.className.replace(/^language-/,'') || 'text';
    const bar = document.createElement('div');
    bar.className = 'code-head';
    bar.innerHTML = `<span>${esc(label)}</span><button>复制代码</button>`;
    const button = bar.lastChild;
    button.onclick = async () => {
      try {
        await navigator.clipboard.writeText(code.textContent);
        button.textContent = '已复制';
      } catch {
        window.getSelection().selectAllChildren(code);
        button.textContent = '已选中，请手动复制';
      }
      setTimeout(() => button.textContent = '复制代码',1800);
    };
    pre.before(bar);
    code.classList.add('hljs');
  }
  for (const table of body.querySelectorAll('table')) {
    const box = document.createElement('div');
    box.className = 'table-wrap';
    table.before(box);
    box.append(table);
  }
}

function prepareMedia(body,post) {
  for (const image of body.querySelectorAll('img')) {
    const src = new URL(image.getAttribute('src'),post.url);
    image.loading = 'lazy';
    image.onerror = () => {
      const note = document.createElement('span');
      note.className = 'missing';
      note.textContent = '图片暂缺 · ' + (image.alt || decode(src.pathname.split('/').pop()));
      image.replaceWith(note);
    };
    if (!image.closest('a')) {
      image.tabIndex = 0;
      image.setAttribute('role','button');
      image.setAttribute('aria-label','放大图片 ' + image.alt);
      image.onclick = () => {
        $('#viewer img').src = image.src;
        $('#viewer img').alt = image.alt;
        $('#viewer').showModal();
      };
      image.onkeydown = e => {
        if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); image.click() }
      };
    }
    image.src = src.href;
  }
  for (const a of body.querySelectorAll('a[href]')) {
    const target = new URL(a.getAttribute('href'),post.url);
    const other = posts.find(p => p.url.origin === target.origin && p.url.pathname === target.pathname);
    a.href = other ? other.href + (target.hash ? '?id=' + target.hash.slice(1) : '') : target.href;
  }
}

function renderArticle(post,sourceText,section) {
  const body = document.createElement('div');
  body.className = 'prose prose-body';
  // Resolve URLs while the fragment is inert, before the browser fetches images.
  const fragment = document.createElement('template');
  fragment.innerHTML = articleMd.render(sourceText);
  prepareMedia(fragment.content,post);
  body.append(fragment.content);
  if (body.firstElementChild?.tagName === 'H1' && body.querySelectorAll('h1').length === 1) {
    body.firstElementChild.remove();
  }
  // Some imported notes use first-level headings for each chapter.
  if (body.querySelector('h1')) {
    for (const h of body.querySelectorAll('h1,h2,h3,h4,h5')) {
      const sub = document.createElement('h' + (Number(h.tagName[1]) + 1));
      sub.append(...h.childNodes);
      h.replaceWith(sub);
    }
  }
  prepareCode(body);
  const headings = [...body.querySelectorAll('h2,h3')];
  const menu = headings.map((heading,i) => {
    const label = heading.textContent;
    const slug = label.trim().toLowerCase().replace(/\s+/g,'-') || String(i+1);
    heading.id = headings.slice(0,i).some(h => h.id === slug) ? slug + '-' + i : slug;
    return `<a class="${heading.localName}-link" href="${esc(post.href)}?id=${encode(heading.id)}">${esc(label)}</a>`;
  }).join('');
  const index = posts.indexOf(post);
  const adjacent = (p,label) => p ? `<a href="${esc(p.href)}"><small>${label}</small>${esc(p.title)}</a>` : '';
  content.innerHTML = `<div class="wrap reading">
    <article><a class="back" href="#/">← 返回首页</a>
    <h1>${esc(post.title)}</h1>${metadata(post)}
    ${menu ? `<details><summary>文章目录</summary>${menu}</details>` : ''}
    <div id="text"></div>
    ${tags(post)}
    <div class="end"><a href="#/archive">← 文章归档</a><a href="${esc(post.url.href)}">Markdown 原文 ↗</a></div>
    <div class="adjacent">${adjacent(posts[index-1],'较新文章')}${adjacent(posts[index+1],'较早文章')}</div>
    </article>
    <aside>${menu ? `<strong>文章目录</strong><div class="toc">${menu}</div>` : ''}
    <a href="${esc(post.href)}" class="back">↑ 返回顶部</a></aside>
  </div>`;
  $('#text').replaceWith(body);
  const target = headings.find(h => h.id === section || h.textContent === section);
  if (target) target.scrollIntoView();
  for (const link of content.querySelectorAll('.toc a,details a,aside .back')) {
    link.onclick = e => {
      if (e.ctrlKey || e.shiftKey || e.metaKey) return;
      e.preventDefault();
      const id = new URLSearchParams(link.hash.split('?')[1]).get('id');
      $('details').open = false;
      history.replaceState(null,'',link.hash);
      if (id) document.getElementById(id)?.scrollIntoView();
      else window.scrollTo(0,0);
    };
  }
}
