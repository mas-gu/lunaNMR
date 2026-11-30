"""ABOUTME: Base dialog class for lunaNMR Qt interface providing common dialog functionality
ABOUTME: Automatically loads stylesheets and provides helpers for OK/Cancel buttons
"""

from pathlib import Path
from typing import Optional
import logging

from PySide6.QtWidgets import QDialog
from PySide6.QtCore import QSize
from PySide6.QtGui import QIcon

logger = logging.getLogger(__name__)


class BaseDialog(QDialog):
    """Base class for dialogs in lunaNMR.

    Provides automatic stylesheet loading, common dialog setup, default sizing,
    window icon handling, and centering helpers.
    """

    def __init__(
        self,
        parent=None,
        title: str = "Dialog",
        default_size: Optional[tuple[int, int]] = None,
        min_size: Optional[tuple[int, int]] = None,
        modal: bool = True,
        icon_path: Optional[str] = None
    ):
        """Initialize the base dialog with common setup.

        Args:
            parent: Parent widget, or None for independent dialog
            title: Dialog title text
            default_size: Default dialog size as (width, height), or None for auto-size
            min_size: Minimum dialog size as (width, height), or None for no minimum
            modal: Whether the dialog should be modal (blocking parent)
            icon_path: Path to dialog icon file, or None for no icon
        """
        super().__init__(parent)

        self._title = title
        self._modal = modal

        self.setWindowTitle(title)
        self.setModal(modal)

        if default_size:
            self.resize(*default_size)

        if min_size:
            self.setMinimumSize(QSize(*min_size))

        if icon_path:
            self._setup_icon(icon_path)

        self._load_stylesheet()

    def _load_stylesheet(self) -> None:
        """Load the main QSS stylesheet from lunaNMR/gui/styles/main.qss.

        Handles missing stylesheet gracefully by logging a warning and continuing
        without styling.
        """
        try:
            base_dir = Path(__file__).parent.parent  # lunaNMR/gui/
            stylesheet_path = base_dir / "styles" / "main.qss"

            if not stylesheet_path.exists():
                logger.warning(
                    f"Stylesheet not found at {stylesheet_path}. "
                    "Dialog will use default Qt styling."
                )
                return

            with open(stylesheet_path, 'r', encoding='utf-8') as f:
                stylesheet = f.read()

            self.setStyleSheet(stylesheet)
            logger.debug(f"Loaded stylesheet from {stylesheet_path}")

        except Exception as e:
            logger.warning(
                f"Failed to load stylesheet: {e}. "
                "Dialog will use default Qt styling."
            )

    def _setup_icon(self, icon_path: str) -> None:
        """Setup dialog icon from file path.

        Args:
            icon_path: Path to icon file
        """
        try:
            icon = QIcon(icon_path)
            if not icon.isNull():
                self.setWindowIcon(icon)
                logger.debug(f"Set dialog icon from {icon_path}")
            else:
                logger.warning(f"Icon file not found or invalid: {icon_path}")
        except Exception as e:
            logger.warning(f"Failed to set dialog icon: {e}")

    def center_on_parent(self) -> None:
        """Center the dialog on its parent window.

        If no parent exists, centers on screen instead.

        Example:
            ```python
            dialog = BaseDialog(parent=main_window)
            dialog.center_on_parent()
            dialog.show()
            ```
        """
        if self.parent():
            parent_geometry = self.parent().frameGeometry()
            dialog_geometry = self.frameGeometry()
            center_point = parent_geometry.center()
            dialog_geometry.moveCenter(center_point)
            self.move(dialog_geometry.topLeft())
        else:
            self.center_on_screen()

    def center_on_screen(self) -> None:
        """Center the dialog on the screen.

        Example:
            ```python
            dialog = BaseDialog()
            dialog.center_on_screen()
            dialog.show()
            ```
        """
        frame_geometry = self.frameGeometry()
        screen_center = self.screen().availableGeometry().center()
        frame_geometry.moveCenter(screen_center)
        self.move(frame_geometry.topLeft())
