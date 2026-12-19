"""Populate the final CAD graphical abstract with the LDL cholesterol results."""
from ehj_revision_graphic import render as render_graphic


def render(book, target):
    render_graphic(book, target, final=True)
