// The optimizer's own account of how it built a result: ingredients it
// excluded or swapped out for safety or compatibility, limits it applied,
// and solutions it withheld. Safety, compatibility and limit notes are
// highlighted; the rest are listed as context.

const KEY_PREFIXES = ['Safety:', 'Compatibility:', 'Limits:']

function isKey(note) {
  return KEY_PREFIXES.some((p) => note.startsWith(p))
}

export default function OptimizerNotes({ notes, dark = false }) {
  if (!Array.isArray(notes) || notes.length === 0) return null
  const ordered = [...notes.filter(isKey), ...notes.filter((n) => !isKey(n))]

  const colors = dark
    ? { title: '#94a3b8', key: '#fbbf24', text: '#94a3b8', border: '#1e3a5f', bg: '#0D1F3C' }
    : { title: '#4E6070', key: '#A67C3A', text: '#6B7A8A', border: '#E2D9CF', bg: '#FAFCFB' }

  return (
    <div
      data-testid="optimizer-notes"
      style={{ marginTop: '1rem', border: `1px solid ${colors.border}`, background: colors.bg,
               borderRadius: '8px', padding: '0.85rem 1rem' }}
    >
      <div style={{ color: colors.title, fontSize: '0.65rem', letterSpacing: '0.1em',
                    textTransform: 'uppercase', fontWeight: 700, marginBottom: '0.5rem' }}>
        How this result was built
      </div>
      {ordered.map((note, i) => (
        <div
          key={i}
          style={{ color: isKey(note) ? colors.key : colors.text, fontSize: '0.8rem',
                   lineHeight: 1.55, marginBottom: '0.3rem', overflowWrap: 'anywhere' }}
        >
          {isKey(note) ? '⚠ ' : '· '}{note}
        </div>
      ))}
    </div>
  )
}
