# -------------------------
# THEMES
# -------------------------

DEFAULT_THEME = ""

GRAY_THEME = """
QWidget {
    background-color: #d9d9d9;
    color: #202020;
    font-size: 14pt;
}

QToolTip {
    color: white;
    background-color: #2b2b2b;
    border: 1px solid #777;
    padding: 4px;
}

QGroupBox {
    font-size: 22pt;
    font-weight: bold;

    border: 1px solid #8a8a8a;
    border-radius: 8px;

    margin-top: 20px;
    padding-top: 16px;

    background-color: #e5e5e5;
}

QGroupBox::title {
    subcontrol-origin: margin;
    left: 10px;

    padding: 4px 10px;

    border: 1px solid #7a7a7a;
    border-radius: 8px;

    background-color: #f0f0f0;

    color: #202020;
}

QPushButton {
    font-size: 16pt;
    font-weight: 400;

    background-color: #eeeeee;

    border: 1px solid #8a8a8a;
    border-radius: 6px;

    padding: 8px;

    color: #202020;
}

QPushButton:hover {
    background-color: #f7f7f7;
    border: 1px solid #5f9ea0;
}

QPushButton:pressed {
    background-color: #d0d0d0;
    border: 1px solid #3f7f7f;
}

QLineEdit, QComboBox {
    background-color: #ffffff;

    border: 1px solid #8a8a8a;
    border-radius: 5px;

    padding: 6px;

    color: #202020;
}

QLineEdit:focus, QComboBox:focus {
    border: 1px solid #5f9ea0;
}

QCheckBox {
    spacing: 6px;
    color: #202020;
}

QProgressBar {
    border: 1px solid #8a8a8a;
    border-radius: 5px;
    background-color: #d0d0d0;
    text-align: center;
}

QProgressBar::chunk {
    background-color: #5f9ea0;
    border-radius: 4px;
}
"""

DARK_THEME = """
QWidget {
    background-color: #2f2f2f;
    color: #f0f0f0;
    font-size: 11pt;
}

QToolTip {
    color: white;
    background-color: #2b2b2b;
    border: 1px solid #777;
    padding: 4px;
}

QGroupBox {
    font-size: 22pt;
    font-weight: bold;

    border: 1px solid #4a4a4a;
    border-radius: 8px;

    margin-top: 18px;
    padding-top: 16px;

    background-color: #353535;
}

QGroupBox::title {
    subcontrol-origin: margin;
    left: 10px;

    padding: 4px 10px;

    color: #f0f0f0;

    border: 1px solid #4f7fbf;
    border-radius: 8px;

    background-color: #252525;
}

QPushButton {
    font-size: 16pt;
    font-weight: 400;

    background-color: #444444;

    border: 1px solid #666666;
    border-radius: 6px;

    padding: 8px;

    color: #f0f0f0;
}

QPushButton:hover {
    background-color: #505050;
    border: 1px solid #5f9ea0;
}

QPushButton:pressed {
    background-color: #5a5a5a;
    border: 1px solid #7fbfbf;
}

QLineEdit, QComboBox {
    background-color: #3b3b3b;

    border: 1px solid #666666;
    border-radius: 5px;

    padding: 6px;

    color: #f0f0f0;
}

QLineEdit:focus, QComboBox:focus {
    border: 1px solid #5f9ea0;
}

QCheckBox {
    spacing: 6px;
    color: #e0e0e0;
}

QProgressBar {
    border: 1px solid #555555;
    border-radius: 5px;
    background-color: #2b2b2b;
    text-align: center;
}

QProgressBar::chunk {
    background-color: #5f9ea0;
    border-radius: 4px;
}
"""

NEON_THEME = """
QWidget {
    background-color: #2b2b2b;
    color: #f0f0f0;
    font-size: 11pt;
}

QToolTip {
    color: white;
    background-color: #2b2b2b;
    border: 1px solid #777;
    padding: 4px;
}

QGroupBox {
    font-size: 22pt;
    font-weight: bold;
    border: 1px solid #00cc66;
    border-radius: 6px;
    margin-top: 20px;
    padding-top: 16px;
}

QGroupBox::title {
    subcontrol-origin: margin;
    left: 10px;
    padding-left: 6px;
    padding-right: 6px;
    padding-top: 4px;
    padding-bottom: 8px;
    border: 1px solid #3399ff;
    border-radius: 8px;
    background-color: #1f1f1f;
}


QPushButton {
    font-size: 16pt;
    background-color: #444444;
    border: 1px solid #00cc66;
    border-radius: 5px;
    padding: 6px;
}

QPushButton:hover {
    background-color: #5a5a5a;
    border: 1px solid #33ff99;
}

QPushButton:pressed {
    border: 2px solid #66ffcc;
    background-color: #5a5a5a;
}

QLineEdit, QComboBox {
    background-color: #3a3a3a;
    border: 2px solid #00cc66;
    padding: 4px;
    border-radius: 4px;
}

QCheckBox {
    spacing: 5px;
}
"""