"""Gives every figure of the documentation a large copy that opens on top of the page.

Why
    In the text, most figures are 720 pixels wide, on a phone about half of that.
    Many of them show more detail than can be read at that size.

What it does
    MkDocs, the program that builds the documentation site, turns each page from
    Markdown into HTML and then calls the function on_page_content() below with that
    HTML. (A function that another program calls at a fixed point of its work is
    called a hook.) For every figure of the page, the function
      - puts the picture into a button, and
      - adds a large copy of the same picture after the figure, hidden at first.
    The pages in docs/ contain plain figures only. A new figure needs no extra work if
    it is written like the others: <figure markdown="span">, then the picture (without a
    link around it), then the caption. Any other form stays as it is, without a large
    copy.

What happens in the browser
    The button opens the large copy. Its Close button, the Esc key or a click beside
    it closes it. The browser does all this by itself, through the HTML attribute
    "popover", without JavaScript. The size and the colours are set in
    docs/stylesheets/extra.css, section "Figures that open on top of the page".

Where it is used
    mkdocs.yml, key "hooks". The script itself does not go online (key "exclude_docs").
    It needs nothing but Python.
"""

import re

# What a figure looks like in the HTML of a page. The pattern has three parts, each in
# brackets, so that the function below can take them apart:
#   1. the opening tag                                <figure>
#   2. the picture, or two: light and dark version    <img ...> <img ...>
#   3. the caption and the closing tag                <figcaption>...</figcaption></figure>
# re.DOTALL lets a part run over several lines, as captions do.
# The signs: [^>]* is everything up to the next >, \s* is any spaces and line breaks,
# (?:...)+ is one picture or more, and .*? stops at the first </figure>, not at the last
# one of the page.
FIGURE = re.compile(r"(<figure[^>]*>)\s*((?:<img [^>]*>\s*)+)(.*?</figure>)", re.DOTALL)


def on_page_content(html, **unused):
    """Add the button and the large copy to every figure of one page.

    Takes: html, the text of the page as HTML. MkDocs also hands over details of the
      page, the settings of the site and the list of its files, which are not needed
      here (unused).
    Gives back: the same HTML with the buttons and the large copies. MkDocs puts it
      between the menus and writes the finished page.
    """
    new_html = html

    # One figure after the other; number is 1 for the first figure of the page.
    for number, figure in enumerate(FIGURE.finditer(html), start=1):
        opening_tag, picture, caption = figure.groups()

        # This name tells the browser which button belongs to which large copy.
        name = f"large-figure-{number}"

        # The picture in the text, now inside the button that opens the large copy.
        open_button = f'<button class="tf-open" popovertarget="{name}">{picture}</button>'

        # The same picture without its width for the text (width="720"): the style
        # sheet sets the width of the large copy.
        large_picture = re.sub(r' width="\d+"', "", picture)

        # autofocus: once the copy is open, the keyboard acts on it. The arrow keys then
        # scroll the picture and not the page below.
        close_button = (
            f'<button class="tf-close" popovertarget="{name}" autofocus>✕ Close</button>'
        )

        # data-search-exclude: the site's search leaves the copy out, otherwise the word
        # "Close" would turn up in the search results of every page with a figure.
        large_copy = (
            f'<div class="tf-full" id="{name}" popover="auto" data-search-exclude>'
            f"{close_button}{large_picture}</div>"
        )

        # Put the new figure and its large copy in the place of the old figure.
        old_figure = figure.group(0)
        new_figure = opening_tag + open_button + caption + large_copy
        new_html = new_html.replace(old_figure, new_figure, 1)

    return new_html
