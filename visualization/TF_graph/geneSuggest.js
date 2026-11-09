// Suggestions under the gene search box: once the word at the cursor has
// at least MIN_CHARS characters, list matching gene names (names starting
// with it first, then names containing it; names already in the box left
// out). Click one, or use Up/Down and Enter/Tab; Escape closes the list.
// Picking a name replaces the word and adds a separator: ", " when the
// list is comma-separated there, otherwise a new line.

const MIN_CHARS = 3;
const MAX_SHOWN = 8;
const SEPARATOR = /[\s,;]/;

// The word around the cursor: [start, end)
export const wordAt = (text, caret) => {
  const start = text.slice(0, caret).search(/[^\s,;]*$/);
  const rest = text.slice(caret).search(SEPARATOR);
  const end = rest === -1 ? text.length : caret + rest;
  return { start, end, word: text.slice(start, end) };
};

// textarea: the search box (DOM element); list: an empty element to hold the
// suggestions; getNames: () => gene names to suggest from
export const geneSuggest = (textarea, list, getNames) => {
  let items = [];
  let active = 0;

  const close = () => {
    items = [];
    list.replaceChildren();
    list.style.display = 'none';
  };

  const pick = (name) => {
    const text = textarea.value;
    const { start, end } = wordAt(text, textarea.selectionStart);
    const before = text.slice(0, start);
    const after = text.slice(end);
    const separator = SEPARATOR.test(after.charAt(0))
      ? ''
      : /,\s*$/.test(before)
        ? ', '
        : '\n';
    textarea.value = before + name + separator + after;
    const caret = (before + name + separator).length;
    textarea.setSelectionRange(caret, caret);
    close();
    // Let the search (and the note under it) update
    textarea.dispatchEvent(new Event('input', { bubbles: true }));
    textarea.focus();
  };

  const render = () => {
    list.replaceChildren(
      ...items.map((name, i) => {
        const item = document.createElement('div');
        item.className = 'gene-suggestion' + (i === active ? ' active' : '');
        item.textContent = name;
        // mousedown, not click: the box would lose focus (and close the
        // list) before a click arrives
        item.addEventListener('mousedown', (event) => {
          event.preventDefault();
          pick(name);
        });
        return item;
      }),
    );
    list.style.display = items.length ? 'block' : 'none';
    if (!items.length) return;
    // Under the box, or above it if there's no room below in the window
    const box = textarea.getBoundingClientRect();
    const below = window.innerHeight - box.bottom >= list.offsetHeight + 4;
    list.style.top = below
      ? `${textarea.offsetTop + textarea.offsetHeight + 2}px`
      : `${textarea.offsetTop - list.offsetHeight - 2}px`;
    list.children[active]?.scrollIntoView({ block: 'nearest' });
  };

  const update = () => {
    const text = textarea.value;
    const { word, start, end } = wordAt(text, textarea.selectionStart);
    if (word.length < MIN_CHARS) return close();
    const query = word.toUpperCase();
    // Names already elsewhere in the box
    const listed = new Set(
      (text.slice(0, start) + ' ' + text.slice(end))
        .split(/[\s,;]+/)
        .map((term) => term.toUpperCase()),
    );
    const names = [...new Set(getNames())].filter(
      (name) => !listed.has(name.toUpperCase()),
    );
    const starts = names.filter((name) => name.toUpperCase().startsWith(query));
    const contains = names.filter(
      (name) =>
        !name.toUpperCase().startsWith(query) &&
        name.toUpperCase().includes(query),
    );
    items = [...starts.sort(), ...contains.sort()].slice(0, MAX_SHOWN);
    // Nothing to suggest once the word is a complete name
    if (items.length === 1 && items[0].toUpperCase() === query) items = [];
    active = 0;
    render();
  };

  textarea.addEventListener('input', (event) => {
    // pick() fires its own input event after closing; don't reopen
    if (event.isTrusted) update();
  });
  textarea.addEventListener('click', update);
  textarea.addEventListener('blur', close);
  textarea.addEventListener('keydown', (event) => {
    if (!items.length) return;
    if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
      event.preventDefault();
      const step = event.key === 'ArrowDown' ? 1 : -1;
      active = (active + step + items.length) % items.length;
      render();
    } else if (event.key === 'Enter' || event.key === 'Tab') {
      event.preventDefault();
      pick(items[active]);
    } else if (event.key === 'Escape') {
      event.preventDefault();
      close();
    }
  });
  close();
};