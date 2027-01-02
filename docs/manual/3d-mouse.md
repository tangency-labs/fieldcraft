# 3D mouse

FieldCraft reads a 3D mouse (a 3Dconnexion SpaceMouse, or another device that declares itself a
HID multi-axis controller) on the desktop app: directly, or on a Mac through the 3Dconnexion driver
while that is installed and running. Plug it in and move the cap: the model
moves like an object in your hand. Push the cap right and the model moves right, pull it towards
you and the model comes closer, twist it and the model turns the same way, tilt it forwards and
the model tips forwards.

The cap follows the orbit style in Settings › Navigation, like the mouse orbit. With the default
mapping, **Twist turns the model**:

- **Turntable** (the default) does not roll the view. Twisting turns the model about the
  vertical and tilting forwards or backwards tips it, short of looking straight down; tilting the
  cap left or right does nothing. A view already rolled (by a free orbit) stays rolled until Home
  or a standard view.
- **Free** turns the model about the screen's own axes, over the top without stopping, and
  tilting the cap left or right rolls the view about the line of sight. With *Turn around the
  vertical axis* on, twisting still turns the model about the vertical. Home, the standard
  views and the 3D mouse's view buttons stand a rolled view upright again.

With the other mapping, **Tilt turns the model**, tilting the cap left or right turns the model
about the vertical, and twisting the cap rolls the view with Free (and does nothing with
Turntable).

The cap turns and zooms about the selection, or else the point of the model under the centre of
the view. It acts only while the FieldCraft window has focus, and a mouse drag that navigates
takes priority over it. The browser version has no access to the device.

## Settings › 3D Mouse

- **Device**: switch the 3D mouse on or off, and see whether a device is connected.
- **Buttons**: what each device button does (fit, a standard view, the 3D mouse menu, rotation
  only, pan and zoom only, or nothing). Press a button to add it to the list.
- **Speed**: an overall speed and one each for pan, zoom and rotation.
- **Motions**: switch each motion on or off, invert it, or change its speed; the bars show what
  the cap reads now.
- **Response**: the response curve (gentler small movements), the dead zone (how far the cap moves
  before the view does) and smoothing.
- **Axes and locks**: the dominant axis (damp the weaker motions, or move only the strongest), a
  lock (rotation only, or pan and zoom only), and the mapping: **Twist turns the model** (the
  default) or **Tilt turns the model** (tilting the cap left or right turns the model instead).

The settings are saved with your preferences. Scripts and AI agents change them with
`view.spacemouse.settings`, `view.spacemouse.set` and `view.spacemouse.button.set`.

## The 3Dconnexion driver and the buttons (Windows)

FieldCraft reads the device without the 3Dconnexion driver, and leaves the driver running. The
driver (3DxWare) has no profile for FieldCraft, so it applies its default one: its own commands
for Menu and Fit (and for the two buttons of a SpaceMouse Wireless or Compact) run on the same
presses FieldCraft reads. Both then happen: a press of Fit fits the view in FieldCraft and runs
the driver's Fit too.

To leave the buttons to FieldCraft, set them to Disabled in the driver for FieldCraft:

1. Start FieldCraft and bring its window to the front.
2. Open 3Dconnexion Settings. With FieldCraft in front, what you change applies to FieldCraft
   only.
3. Go to **Buttons** and set each button you want FieldCraft to handle (Menu, Fit, and on a
   SpaceMouse Wireless or Compact its two buttons) to **Disabled**.
4. Close the window. The driver saves its profile for FieldCraft itself.

In the Buttons section of Settings › 3D Mouse, the "3Dconnexion driver" row says whether the
driver also handles the buttons or leaves them to FieldCraft; `view.spacemouse.driver.status`
reports the same. FieldCraft only reads the driver's profile: it never writes, restarts or
changes anything of the driver's. To undo, set the buttons back in 3Dconnexion Settings.
