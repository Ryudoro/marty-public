class ConversionError(RuntimeError):
    """Base error raised by the converter."""


class UFOImportError(ConversionError):
    """Raised when a UFO package cannot be imported or inspected."""


class UnsupportedStructureError(ConversionError):
    """Raised when a Lorentz or colour structure has no MARTY translation."""
