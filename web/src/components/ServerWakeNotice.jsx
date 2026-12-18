// The free API host sleeps after a period without traffic and takes up to a
// minute to wake. This pings /health as soon as the app opens, so the server
// is usually awake by the time someone runs a formulation, and tells the
// visitor what is happening if the ping is slow instead of leaving them on a
// silent spinner.
import { useCallback, useEffect, useRef, useState } from 'react'
import { api } from '../api/client'

const SLOW_AFTER_MS = 2500 // a warm server answers well under this
const GIVE_UP_AFTER_MS = 120000
const RETRY_EVERY_MS = 5000
const READY_MESSAGE_MS = 4000

export default function ServerWakeNotice() {
  // checking -> (ready | waking -> ready | unreachable)
  const [status, setStatus] = useState('checking')
  const [showReady, setShowReady] = useState(false)
  const run = useRef(0)

  const wake = useCallback(() => {
    const id = ++run.current
    const started = Date.now()
    let wasSlow = false
    const slowTimer = setTimeout(() => {
      if (run.current === id) {
        wasSlow = true
        setStatus('waking')
      }
    }, SLOW_AFTER_MS)

    const attempt = () => {
      api.health()
        .then(() => {
          if (run.current !== id) return
          clearTimeout(slowTimer)
          setStatus('ready')
          if (wasSlow) setShowReady(true)
        })
        .catch(() => {
          if (run.current !== id) return
          if (Date.now() - started > GIVE_UP_AFTER_MS) {
            clearTimeout(slowTimer)
            setStatus('unreachable')
          } else {
            setTimeout(attempt, RETRY_EVERY_MS)
          }
        })
    }
    attempt()
  }, [])

  useEffect(() => {
    wake()
    return () => { run.current += 1 }
  }, [wake])

  useEffect(() => {
    if (!showReady) return undefined
    const t = setTimeout(() => setShowReady(false), READY_MESSAGE_MS)
    return () => clearTimeout(t)
  }, [showReady])

  let tone = null
  let message = null
  if (status === 'waking') {
    tone = { bg: '#FFF8EC', border: '#E8C98A', text: '#7A5A1E' }
    message = 'Waking up the server. The free host sleeps when idle, so the first run can take up to a minute. You can fill in your brief meanwhile.'
  } else if (status === 'unreachable') {
    tone = { bg: '#FDF0EF', border: '#E5B3AE', text: '#8A2E25' }
    message = 'The server is not responding right now.'
  } else if (status === 'ready' && showReady) {
    tone = { bg: '#EEF7F4', border: '#A9D3C8', text: '#1A7C6E' }
    message = 'Server is ready.'
  }
  if (!message) return null

  return (
    <div
      role="status"
      aria-live="polite"
      data-testid="server-wake-notice"
      style={{
        display: 'flex', alignItems: 'center', gap: '0.75rem', flexWrap: 'wrap',
        background: tone.bg, border: `1px solid ${tone.border}`, color: tone.text,
        borderRadius: '8px', padding: '0.65rem 0.9rem', marginBottom: '1rem',
        fontSize: '0.85rem', lineHeight: 1.5,
      }}
    >
      {status === 'waking' && (
        <span
          aria-hidden="true"
          style={{
            width: '0.8rem', height: '0.8rem', flexShrink: 0, borderRadius: '50%',
            border: `2px solid ${tone.border}`, borderTopColor: tone.text,
            animation: 'if-wake-spin 0.9s linear infinite',
          }}
        />
      )}
      <span style={{ flex: 1, minWidth: '12rem' }}>{message}</span>
      {status === 'unreachable' && (
        <button
          onClick={() => { setStatus('checking'); wake() }}
          style={{
            background: '#fff', border: `1px solid ${tone.border}`, color: tone.text,
            borderRadius: '6px', padding: '0.3rem 0.8rem', fontWeight: 650, cursor: 'pointer',
          }}
        >
          Try again
        </button>
      )}
      <style>{'@keyframes if-wake-spin { to { transform: rotate(360deg) } }'}</style>
    </div>
  )
}
