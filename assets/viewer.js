/* Each project owns its controls. Resolve the archive from the download link. */
(() => {
  const base = new URL('.', document.currentScript.src);
  const scripts = new Map();
  function load(file) {
    if (!scripts.has(file)) scripts.set(file, new Promise((resolve, reject) => {
      const script = document.createElement('script');
      script.src = new URL('vendor/' + file, base);
      script.dataset.manual = '';
      script.onload = resolve;
      script.onerror = () => {
        scripts.delete(file);
        script.remove();
        reject(new Error('Could not load the code viewer. Check the assets folder and retry.'));
      };
      document.head.append(script);
    }));
    return scripts.get(file);
  }
  const types = new Map(Object.entries({
    py:'python', js:'javascript', mjs:'javascript', ts:'typescript', html:'markup',
    xml:'markup', svg:'markup', css:'css', m:'matlab', md:'markdown', json:'json',
    csv:'csv', txt:'plain', log:'plain', sh:'bash', tex:'latex', yml:'yaml',
    yaml:'yaml', c:'c', h:'c', cpp:'cpp', hpp:'cpp', java:'java', jl:'julia',
    r:'r', toml:'toml', ipynb:'json', ini:'ini', gitignore:'plain'
  }));
  const el = (tag, text, cls) => {
    const n = document.createElement(tag);
    if (text !== undefined) n.textContent = text;
    if (cls) n.className = cls;
    return n;
  };
  for (const [i, project] of [...document.querySelectorAll('[data-code-project]')].entries()) {
    const toggle = project.querySelector('[data-browse]');
    const zip = project.querySelector('[data-archive]');
    const box = project.querySelector('[data-viewer]');
    if (!toggle || !zip || !box) continue;
    box.id ||= 'source-panel-' + i;
    toggle.setAttribute('aria-controls', box.id);
    toggle.setAttribute('aria-expanded', 'false');
    const status = el('div', '', 'source-status');
    status.setAttribute('role','status');
    const layout = el('div', undefined, 'source-layout');
    const tree = el('div', undefined, 'source-tree');
    const pane = el('div', undefined, 'source-pane');
    const toolbar = el('div', undefined, 'source-toolbar');
    const path = el('strong','Select a file');
    const copy = el('button','Copy code');
    copy.type = 'button';
    const pre = el('pre');
    pre.tabIndex = 0;
    const code = el('code');
    const numbers = el('span', '', 'source-lines');
    numbers.setAttribute('aria-hidden','true');
    pre.append(numbers,code);
    toolbar.append(path,copy);
    pane.append(toolbar,pre);
    layout.append(tree,pane);
    box.append(status,layout);
    let loaded = false, busy = false, current = '', token = 0, timer;
    copy.onclick = async () => {
      const id = token;
      try {
        await navigator.clipboard.writeText(current);
        if (token !== id) return;
        copy.textContent = 'Copied';
        clearTimeout(timer);
        timer = setTimeout(() => copy.textContent = 'Copy code', 1800);
      } catch {
        const range = document.createRange();
        range.selectNodeContents(code);
        const sel = getSelection();
        sel.removeAllRanges();
        sel.addRange(range);
        status.textContent = 'Code selected. Use Ctrl+C or Command+C to copy.';
      }
    };
    async function select(entry, button) {
      const id = ++token;
      tree.querySelector('[aria-current]')?.removeAttribute('aria-current');
      button.setAttribute('aria-current','true');
      path.textContent = entry.name;
      pre.setAttribute('aria-label',entry.name);
      pre.scrollTo(0,0);
      copy.disabled = true;
      copy.textContent = 'Copy code';
      code.textContent = numbers.textContent = '';
      status.textContent = 'Reading file…';
      const ext = entry.name.split('.').pop().toLowerCase();
      const language = types.get(ext) || (/^(license|readme|makefile)$/i.test(button.textContent) ? 'plain' : null);
      try {
        if (!language) throw Error('No text preview for this file type. Use Download Code to access the original.');
        if (entry._data?.uncompressedSize > 524288) throw Error('Preview limit is 512 KiB. Use Download Code for this file.');
        const text = await entry.async('string');
        if (id !== token) return;
        if (text.includes('\0')) throw Error('Binary file. Use Download Code to access the original.');
        current = text;
        code.textContent = text;
        const count = text ? text.split('\n').length - Number(text.endsWith('\n')) : 0;
        numbers.textContent = Array.from({length:count}, (_,j)=>j+1).join('\n');
        copy.disabled = !text;
        status.textContent = text ? '' : 'This file is empty.';
        if (text && language !== 'plain' && text.length < 120000) {
          try {
            code.innerHTML = Prism.highlight(text, Prism.languages[language], language);
          } catch {
            code.textContent = text;
            status.textContent = 'Syntax highlighting unavailable. Showing plain text.';
          }
        }
      } catch (err) {
        if (id === token) status.textContent = err.message;
      }
    }
    async function openArchive() {
      if (busy || loaded) return;
      busy = true;
      layout.hidden = true;
      status.textContent = 'Loading source archive…';
      box.setAttribute('aria-busy','true');
      try {
        if (location.protocol === 'file:') throw Error('Open this page through GitHub Pages or a local HTTP server to browse files. Download Code also works offline.');
        const [response] = await Promise.all([fetch(zip.href),load('jszip.min.js'),load('prism.bundle.js')]);
        if (!response.ok) throw Error('Archive request failed (HTTP ' + response.status + ').');
        status.textContent = 'Opening archive…';
        const archive = await JSZip.loadAsync(await response.arrayBuffer());
        const root = new Map();
        for (const entry of Object.values(archive.files)) {
          if (entry.dir || /(^|\/)(__MACOSX|\.DS_Store)(\/|$)/.test(entry.name)) continue;
          const parts = entry.name.split('/').filter(Boolean);
          const last = parts.pop();
          let branch = root;
          for (const part of parts) {
            if (!branch.has(part)) branch.set(part,new Map());
            branch = branch.get(part);
          }
          branch.set(last,entry);
        }
        if (!root.size) throw Error('No files found in this archive.');
        tree.replaceChildren(el('strong','Files'));
        let first, preferred;
        function fill(branch, parent) {
          const sorted = [...branch].sort(([a,x],[b,y]) =>
            Number(y instanceof Map)-Number(x instanceof Map) || a.localeCompare(b));
          for (const [name,item] of sorted) {
            if (item instanceof Map) {
              const folder = el('details');
              folder.append(el('summary',name));
              parent.append(folder);
              fill(item,folder);
            } else {
              const file = el('button',name);
              file.type = 'button';
              file.title = item.name;
              file.onclick = () => select(item,file);
              parent.append(file);
              if (types.has(name.split('.').pop().toLowerCase())) first ||= file;
              if (item.name === project.dataset.startFile) preferred = file;
            }
          }
        }
        fill(root,tree);
        const start = preferred || first || tree.querySelector('button');
        for (let n=start.parentNode; n!==tree; n=n.parentNode) n.open=true;
        layout.hidden = false;
        loaded = true;
        start.click();
      } catch (err) {
        status.textContent = 'Unable to open source. ' + err.message + ' ';
        const retry = el('button','Retry');
        retry.type = 'button';
        retry.onclick = openArchive;
        status.append(retry);
      } finally {
        busy = false;
        box.removeAttribute('aria-busy');
      }
    }
    toggle.onclick = () => {
      box.hidden = !box.hidden;
      toggle.setAttribute('aria-expanded', String(!box.hidden));
      toggle.textContent = box.hidden ? 'Browse Source Code' : 'Close Source Code';
      if (!box.hidden) openArchive();
    };
  }
})();
