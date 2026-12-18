import { useEffect, useState } from 'react'
import { QueryClient, QueryClientProvider } from '@tanstack/react-query'
import Sidebar from './components/Sidebar'
import ServerWakeNotice from './components/ServerWakeNotice'
import Formulate from './pages/Formulate'
import EcoMetrics from './pages/EcoMetrics'
import Certifications from './pages/Certifications'
import Stability from './pages/Stability'
import Carbon from './pages/Carbon'
import Regulatory from './pages/Regulatory'
import Pareto from './pages/Pareto'
import QSAR from './pages/QSAR'
import Reformulation from './pages/Reformulation'
import Memory from './pages/Memory'
import Pharma from './pages/Pharma'
import Suppliers from './pages/Suppliers'
import SDS from './pages/SDS'
import History from './pages/History'
import { useAuth } from './auth/AuthContext'

const queryClient = new QueryClient()

const PAGES = {
  formulate: Formulate,
  eco: EcoMetrics,
  certifications: Certifications,
  stability: Stability,
  carbon: Carbon,
  regulatory: Regulatory,
  pareto: Pareto,
  qsar: QSAR,
  reformulation: Reformulation,
  memory: Memory,
  pharma: Pharma,
  suppliers: Suppliers,
  sds: SDS,
  history: History,
}

export default function App() {
  const auth = useAuth()
  const [activePage, setActivePage] = useState('formulate')
  const [isMobile, setIsMobile] = useState(() => {
    if (typeof window === 'undefined') return false
    return window.innerWidth < 960
  })
  const PageComponent = PAGES[activePage] || Formulate
  const publicMode = import.meta.env.VITE_PUBLIC_MODE !== '0'

  useEffect(() => {
    function onResize() {
      setIsMobile(window.innerWidth < 960)
    }
    window.addEventListener('resize', onResize)
    return () => window.removeEventListener('resize', onResize)
  }, [])

  return (
    <QueryClientProvider client={queryClient}>
      <div style={{
        display: 'flex',
        flexDirection: isMobile ? 'column' : 'row',
        minHeight: '100vh',
        background: 'transparent',
        color: '#111827',
      }}>
        <Sidebar activePage={activePage} setActivePage={setActivePage} auth={auth} isMobile={isMobile} />
        <main style={{
          flex: 1,
          minWidth: 0,
          width: '100%',
          padding: isMobile ? '0.85rem' : '2rem',
          overflowY: 'auto',
          overflowX: 'hidden',
          boxSizing: 'border-box',
          background: 'transparent',
        }}>
          <ServerWakeNotice />
          <PageComponent />
        </main>
      </div>
    </QueryClientProvider>
  )
}
